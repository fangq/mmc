/***************************************************************************//**
**  \mainpage Mesh-based Monte Carlo (MMC) - a 3D photon simulator
**
**  \author Qianqian Fang <q.fang at neu.edu>
**  \copyright Qianqian Fang, 2010-2026
**
**  \section slicense License
**          GPL v3, see LICENSE.txt for details
*******************************************************************************/

/***************************************************************************//**
\file    mmc_jdata.cpp

@brief   JSON, BJData and JData input and output of mmc, through jdai

Everything that reads or writes JSON, binary JSON (BJData) or JData-annotated arrays:
the JSON input file (with its mesh: MeshNode, MeshElem, MeshSurf, MeshROI) and --json
fragments, the --dumpjson output, the JNIfTI (.jnii/.bnii) volumes and Jacobians, the
detected photon and trajectory files (.jdt/.jdb) and the NeuroJSON.io listing. The
library is jdai (https://github.com/NeuroJSON/jdai), embedded as one header in
jdai/jdai.hpp. mmclab and pmmc (MCX_CONTAINER) read no JSON and do not build this unit.

The functions keep the C interface of mmc_utils.h; mmc_utils.c stays C.
*******************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <string>
#include <vector>

#include "mcx_jdata.hpp"
#include "mmc_utils.h"
#include "mmc_const.h"

#ifndef MCX_CONTAINER

using mcxj::jdata;

extern "C" {
    extern char flagset[256];
    extern const char* zipformat[];
    extern const char* outputformat[];
    extern const char outputtype[];
    extern const char* srctypeid[];
    extern const char debugflag[];
    extern const char raytracing[];
    /** elements of the source pattern read from the input (checked against Param1/Param2 later) */
    extern size_t srcpatternlen;
}

/** bytes of the array the last JData decoding produced (mcx_jdecode keeps it) */
static size_t mcx_jdata_bytes = (size_t) -1;

/*==============================================================================
  Helpers (shared with mcx and mcxcl)
==============================================================================*/

namespace {

/** a member of parent, else the member named idfull at the root (inputs may give "Domain.Dim" there) */
struct JsonInput {
    const jdata* root;

    const jdata* obj(const jdata* parent, const char* id, const char* idfull) const {
        const jdata* v = mcxj::find(parent, id);
        return (v || idfull == NULL) ? v : mcxj::find(root, idfull);
    }
    double num(const jdata* parent, const char* id, const char* idfull, double fallback) const {
        const jdata* v = obj(parent, id, idfull);
        return v ? mcxj::num(v) : fallback;
    }
    int inum(const jdata* parent, const char* id, const char* idfull, int fallback) const {
        const jdata* v = obj(parent, id, idfull);
        return v ? mcxj::inum(v) : fallback;
    }
    /** a string member; NULL if it is not a string, fallback if it is absent */
    const char* str(const jdata* parent, const char* id, const char* idfull, const char* fallback) const {
        const jdata* v = obj(parent, id, idfull);
        return v ? mcxj::str(v) : fallback;
    }
    /** a string member that must be a string when present */
    const char* needstr(const jdata* parent, const char* id, const char* idfull, const char* fallback) const {
        const char* s = str(parent, id, idfull, fallback);

        if (s == NULL) {
            char msg[MAX_PATH_LENGTH];
            snprintf(msg, MAX_PATH_LENGTH, "%s must be a string", idfull ? idfull : id);
            MMC_ERROR(-1, msg);
        }

        return s;
    }
};

/** a row (list or 1-D array) of at least minlen numbers */
void mcx_json_needrow(const jdata* row, size_t minlen, const char* path) {
    if (!mcxj::isarray(row) || mcxj::len(row) < minlen) {
        char msg[MAX_PATH_LENGTH];
        snprintf(msg, MAX_PATH_LENGTH, "%s must be an array of at least %d numbers", path, (int)minlen);
        MMC_ERROR(-1, msg);
    }
}

/** bytes of a JData element type, 0 if it is not a numeric one */
int mcx_jdata_typesize(const std::string& type) {
    jdai::DType t;

    if (type == "uchar") {
        return 1;
    }

    if (!jdai::dtype_from_name(type, t) || t == jdai::DType::Half) {
        return 0;
    }

    return (int)jdai::dtype_size(t);
}

/** the JData element type of a name ("uint8", "single", ...) */
jdai::DType mcx_dtype(const char* type) {
    jdai::DType t = jdai::DType::UInt8;

    if (!jdai::dtype_from_name(type, t)) {
        MMC_ERROR(-1, "unsupported JData array type");
    }

    return t;
}

/**
 * The JData form of an older mcx file: an uncompressed array written as a base64 string in
 * _ArrayData_ (not part of the JData specification, which stores it as _ArrayZipType_ "base64")
 */
jdata mcx_jdata_legacy(const jdata& obj) {
    const jdata* data = mcxj::find(&obj, "_ArrayData_");

    if (data == NULL || !data->is_string()) {
        return obj;
    }

    jdata fixed = jdata::object();

    for (const auto& m : obj.members()) {
        if (m.first == "_ArrayData_") {
            fixed["_ArrayZipType_"] = "base64";
            fixed["_ArrayZipData_"] = m.second;
        } else if (m.first != "_ArrayZipType_" && m.first != "_ArrayZipData_" && m.first != "_ArrayZipSize_") {
            fixed[m.first] = m.second;
        }
    }

    return fixed;
}

/**
 * @brief Decode a JData array (an annotated object, or a typed array of a binary file) into a
 *        malloc'ed buffer in row-major order
 *
 * @param[in] obj: the array node
 * @param[out] vol: the data, replacing (and freeing) a previous buffer
 * @param[out] ndim, dims: its dimensions (at most maxdim are stored)
 * @param[out] type: its JData type name
 * @param[in] setmedia: infer the volume format (cfg->mediabyte) from the type unless -K or Domain.MediaFormat gave it
 */
int mcx_jdecode(const jdata* obj, void** vol, int* ndim, uint* dims, int maxdim, std::string& type, mcconfig* cfg, int setmedia) {
    jdata arr;
    size_t elemnum = 1;
    bool islist = false;

    mcx_jdata_bytes = 0;

    if (obj && obj->is_ndarray()) {
        arr = *obj;
        type = jdai::dtype_name(arr.nd().dtype);
    } else {
        if (obj == NULL || !obj->is_object()) {
            MMC_ERROR(-1, "a JData array must be an object with _ArrayType_, _ArraySize_ and _ArrayData_ or _ArrayZipData_");
        }

        const jdata* vtype = mcxj::find(obj, "_ArrayType_");
        const jdata* vsize = mcxj::find(obj, "_ArraySize_");
        const jdata* vdata = mcxj::find(obj, "_ArrayData_");
        const jdata* ztype = vdata ? NULL : mcxj::find(obj, "_ArrayZipType_");

        if (vdata == NULL) {
            vdata = mcxj::find(obj, "_ArrayZipData_");
        }

        /* every annotation is checked before any of it is used */
        if (!mcxj::str(vtype) || mcx_jdata_typesize(vtype->str()) == 0) {
            MMC_ERROR(-1, "a JData array needs an _ArrayType_ naming a numeric type, such as \"uint8\" or \"single\"");
        }

        if (vsize == NULL || !(mcxj::isarray(vsize) || vsize->is_number())) {
            MMC_ERROR(-1, "a JData array needs an _ArraySize_ of positive integers");
        }

        if (ztype && (!ztype->is_string() || !(vdata && (vdata->is_string() || vdata->is_ndarray() || vdata->is_array())))) {
            MMC_ERROR(-1, "_ArrayZipType_ and _ArrayZipData_ must both be strings");
        }

        if (vdata == NULL) {
            MMC_ERROR(-1, "No _ArrayZipData_ or _ArrayData_ field is found");
        }

        type = vtype->str();

        /* a 1-D size may be written as a plain number */
        size_t n = vsize->is_number() ? 1 : mcxj::len(vsize);

        if (n < 1) {
            MMC_ERROR(-1, "a JData array needs an _ArraySize_ of positive integers");
        }

        for (size_t i = 0; i < n; i++) {
            double d = vsize->is_number() ? mcxj::num(vsize) : mcxj::at(vsize, i);

            if (!(d >= 1 && d <= 2147483647.0 && d == floor(d))) {
                MMC_ERROR(-1, "a JData array needs an _ArraySize_ of positive integers");
            }

            elemnum *= (size_t)d;

            if (elemnum > ((size_t)1 << 40)) {
                MMC_ERROR(-1, "the JData array is too large");
            }
        }

        /* compressed in chunks (_ArrayChunks_): a list of payloads, which jdai checks and joins */
        if (vdata->is_array() && !ztype) {
            islist = true;

            if (vdata->size() > 0 && !(*vdata)[0].is_number() && !(*vdata)[0].is_bool()) {
                MMC_ERROR(-1, "JData array constructs are not supported");
            }

            if (vdata->size() > elemnum) {
                MMC_ERROR(-1, "the JData array holds more values than its _ArraySize_ says");
            }
        } else if (!vdata->is_string() && !vdata->is_ndarray() && !vdata->is_array()) {
            MMC_ERROR(-1, "JData array constructs are not supported");
        }

        /* any codec of the embedded jdai: the -Z methods, and slabelac/labelac (label volumes) */
        if (ztype && !jdai::codec::has_method(ztype->str().c_str())) {
            char msg[MAX_PATH_LENGTH];
            snprintf(msg, MAX_PATH_LENGTH, "the JData array uses an unsupported _ArrayZipType_ (%s)", ztype->str().c_str());
            MMC_ERROR(-1, msg);
        }

        jdai::DecodeOptions dopt;
        dopt.order = jdai::DecodeOptions::RowMajor;

        try {
            jdata fixed = mcx_jdata_legacy(*obj);

            /* a list shorter than _ArraySize_ fills the start of a zero-filled array */
            if (islist && vdata->size() < elemnum) {
                jdata& d = fixed["_ArrayData_"];

                while (d.size() < elemnum) {
                    d.push_back(0);
                }
            }

            if (!jdai::jdata_decode_array(fixed, arr, dopt) || !arr.is_ndarray()) {
                MMC_ERROR(-1, "the JData array data could not be decoded");
            }
        } catch (const jdai::Error& e) {
            char msg[MAX_PATH_LENGTH];
            snprintf(msg, MAX_PATH_LENGTH, "the JData array data could not be decoded: %s", e.what());
            MMC_ERROR(-1, msg);
        }
    }

    /* only infer the media format from the array type if the input did not set it */
    if (setmedia && !flagset['K']) {
        if (type.find("int8") != std::string::npos) {
            cfg->mediabyte = 1;
        } else if (type.find("int16") != std::string::npos) {
            cfg->mediabyte = 2;
        } else if (type.find("double") != std::string::npos || type.find("int64") != std::string::npos) {
            MMC_ERROR(-1, "8-byte volume array is not supported");
        } else {
            cfg->mediabyte = 4;
        }
    }

    jdai::NDArray nd = arr.nd().to_order(jdai::Order::RowMajor);

    if (nd.complex) {
        MMC_ERROR(-1, "complex JData arrays are not supported");
    }

    /* an integer list read into a volume has the width of the volume format, as before */
    if (islist && setmedia && (cfg->mediabyte == 1 || cfg->mediabyte == 2) && jdai::dtype_is_integer(nd.dtype)) {
        jdai::DType want = (cfg->mediabyte == 1) ? jdai::DType::UInt8 : jdai::DType::UInt16;

        if (want != nd.dtype) {
            jdai::NDArray conv = jdai::NDArray::make(want, nd.dims);

            for (uint64_t k = 0; k < nd.numel(); k++) {
                double v = nd.get(k);

                switch (want) {
                    case jdai::DType::UInt8:
                        conv.mutable_data<uint8_t>()[k] = (uint8_t)(int64_t)v;
                        break;

                    case jdai::DType::UInt16:
                        conv.mutable_data<uint16_t>()[k] = (uint16_t)(int64_t)v;
                        break;

                    case jdai::DType::UInt32:
                        conv.mutable_data<uint32_t>()[k] = (uint32_t)(int64_t)v;
                        break;

                    default:
                        conv.mutable_data<uint64_t>()[k] = (uint64_t)(int64_t)v;
                }
            }

            nd = conv;
        }
    }

    *ndim = (int)nd.dims.size();

    for (int i = 0; i < *ndim && i < maxdim; i++) {
        dims[i] = (uint)nd.dims[i];
    }

    if (*vol) {
        free(*vol);
    }

    *vol = malloc(nd.nbytes() > 0 ? nd.nbytes() : 1);
    memcpy(*vol, nd.bytes(), nd.nbytes());
    mcx_jdata_bytes = nd.nbytes();
    cfg->isrowmajor = 1;

    if (!islist && obj && !obj->is_ndarray() && mcx_jdata_bytes < elemnum * (size_t)mcx_jdata_typesize(type)) {
        MMC_ERROR(-1, "the JData array holds fewer values than its _ArraySize_ says");
    }

    return 0;
}

/** the codec name of a -Z zip method index */
const char* mcx_zipname(int zipid) {
    return (zipid >= 0 && zipid < 7) ? zipformat[zipid] : "zlib";
}

/**
 * The save settings of a file: the -Z codec and the --jdata options. "base64" (-Z base64) means
 * no compression: JSON stores the bytes as base64 text (_ArrayZipType_ "base64"), BJData stores
 * typed arrays. isvolume: the chunk settings apply (the volume of a .jnii/.bnii file)
 */
neurojson::SaveOptions mcx_saveopt(mcconfig* cfg, bool isbjd, bool isvolume) {
    neurojson::SaveOptions o;
    const char* method = mcx_zipname(cfg->zipid);

    o.format = isbjd ? jdai::Format::BJData : jdai::Format::JSON;
    o.mmap = neurojson::SaveOptions::MmapOff;
    o.jdata.compression = (cfg->zipid == zmBase64) ? (isbjd ? "" : "base64") : method;
    o.jdata.level = (cfg->zipid == zmBase64) ? 0 : cfg->ziplevel; /* for base64, jdai's level is zmat's line-wrapping mode */
    o.jdata.threads = cfg->zipthread;
    o.jdata.compress_min = cfg->zipmin;
    o.jdata.shuffle = cfg->zipshuffle;
    o.jdata.keep_order = true;
    o.jdata.enums = false;
    o.json.indent = "\t";
    o.json.nonfinite = jdai::JsonWriteOptions::NonFiniteJData;
    o.json.final_newline = true;
    o.binary.align = (size_t)cfg->bjalign;
    /* lists of objects (Info.Media) as plain BJData: older readers, such as jsonlab 2.9.8, have no SoA records */
    o.binary.soa = jdai::WriteOptions::SoAOff;

    if (isvolume) {
        if (cfg->zipchunkndim < 0) {
            o.jdata.chunk_auto = true;
        } else {
            for (int i = 0; i < cfg->zipchunkndim; i++) {
                o.jdata.chunks.push_back(cfg->zipchunks[i]);
            }
        }

        o.jdata.chunk_index = (cfg->zipindex != 0);
        o.jdata.chunk_constants = (cfg->zipconst != 0);
    }

    return o;
}

/** an N-D array over an mcx buffer (not copied: the buffer must outlive the save) */
jdata mcx_ndarray(const void* data, jdai::DType t, const std::vector<uint64_t>& dims, bool iscol) {
    jdai::NDArray a;
    a.dtype = t;
    a.dims = dims;
    a.order = iscol ? jdai::Order::ColMajor : jdai::Order::RowMajor;
    a.buf.data = (uint8_t*)data;
    a.buf.size = a.nbytes();
    return jdata(a);
}

/** a list of n floats (a JSON list, not a typed array) */
jdata mcx_floatlist(const float* v, int n) {
    jdata arr = jdata::array();

    for (int i = 0; i < n; i++) {
        arr.push_back(v[i]);
    }

    return arr;
}

/** a list of n integers */
template <typename T>
jdata mcx_intlist(const T* v, int n) {
    jdata arr = jdata::array();

    for (int i = 0; i < n; i++) {
        arr.push_back(v[i]);
    }

    return arr;
}

/** a list of strings */
jdata mcx_strlist(std::initializer_list<const char*> items) {
    jdata arr = jdata::array();

    for (const char* s : items) {
        arr.push_back(s);
    }

    return arr;
}

/** save a document to a file, compressing its arrays; the compression ratio is printed as before */
void mcx_jsave(const jdata& root, const char* fname, const neurojson::SaveOptions& o, bool append, size_t rawbytes, mcconfig* cfg) {
    std::string bytes;
    bool zipped = !o.jdata.compression.empty() && o.jdata.compression != "base64";

    if (rawbytes && !cfg->isdumpjson) {
        MMC_FPRINTF(cfg->flog, "%s [%s] ...", "compressing data", o.jdata.compression.empty() ? "none" : o.jdata.compression.c_str());
    }

    try {
        bytes = jdai::save_bytes(root, o);
    } catch (const std::exception& e) {
        char msg[MAX_PATH_LENGTH];
        snprintf(msg, MAX_PATH_LENGTH, "error when converting to JSON: %s", e.what());
        MMC_ERROR(-1, msg);
    }

    if (rawbytes && !cfg->isdumpjson) {
        /* JSON files hold base64 text: their size is the size "after encoding" */
        MMC_FPRINTF(cfg->flog, "%s: %.1f%%\n", ((zipped && o.format == jdai::Format::BJData) ? "compression ratio" : "after encoding"), bytes.size() * 100.f / rawbytes);
    }

    if (!strcmp(fname, "-")) {
        fwrite(bytes.data(), 1, bytes.size(), cfg->flog);
        return;
    }

    FILE* fp = fopen(fname, append ? "ab" : "wb");

    if (fp == NULL) {
        MMC_ERROR(-2, "can not save data to disk");
    }

    fwrite(bytes.data(), 1, bytes.size(), fp);
    fclose(fp);
}

/** parse JSON text, printing the text around an error; NULL if it is not valid */
jdata* mcx_jparse(const char* text, bool showerror) {
    std::string fixed;

    if (mcxj::lenient(text, fixed)) {
        text = fixed.c_str();
    }

    try {
        return new jdata(jdai::parse_json(text, strlen(text)));
    } catch (const jdai::Error& e) {
        size_t len = strlen(text);

        if (showerror && e.pos() < len) {
            size_t pos = e.pos(), from = (pos >= 50) ? pos - 50 : 0;
            MMC_FPRINTF(stderr, "%.*s<error>%.50s\n", (int)(pos - from), text + from, text + pos);
        }
    } catch (const std::exception&) {
    }

    return NULL;
}

} // namespace

/*==============================================================================
  JSON input
==============================================================================*/

namespace {

/** a JData array member given to --jdata / Session.JData: the chunk shape */
void mcx_setchunks(mcconfig* cfg, const char* spec) {
    if (!strcmp(spec, "auto")) {
        cfg->zipchunkndim = -1;
        return;
    }

    cfg->zipchunkndim = 0;

    if (!strcmp(spec, "0") || !strcmp(spec, "none") || spec[0] == '\0') {
        return;
    }

    const char* p = spec;

    while (*p && cfg->zipchunkndim < 8) {
        char* end = NULL;
        long v = strtol(p, &end, 10);

        if (end == p || v <= 0) {
            MMC_ERROR(-1, "the chunk shape of --jdata must be 'auto', 0 or positive integers such as 64x64x64");
        }

        cfg->zipchunks[(int)cfg->zipchunkndim++] = (unsigned int)v;
        p = end;

        if (*p == 'x' || *p == 'X' || *p == ',' || *p == '*') {
            p++;
        } else if (*p) {
            MMC_ERROR(-1, "the chunk shape of --jdata must be 'auto', 0 or positive integers such as 64x64x64");
        }
    }
}

/** one --jdata key=value setting; returns 0, or -1 for an unknown key */
int mcx_setjdataopt(mcconfig* cfg, const std::string& key, const std::string& val) {
    std::string k;

    for (char c : key) {
        k += (char)tolower((int)c);
    }

    long v = atol(val.c_str());

    if (k == "level") {
        cfg->ziplevel = (int)v;
    } else if (k == "thread" || k == "threads") {
        cfg->zipthread = (int)v;
    } else if (k == "chunk" || k == "chunks") {
        mcx_setchunks(cfg, val.c_str());
    } else if (k == "index" || k == "chunkindex") {
        cfg->zipindex = (v != 0);
    } else if (k == "const" || k == "chunkconst") {
        cfg->zipconst = (v != 0);
    } else if (k == "shuffle") {
        cfg->zipshuffle = (int)v;
    } else if (k == "min" || k == "compressmin") {
        cfg->zipmin = (unsigned int)(v < 0 ? 0 : v);
    } else if (k == "align") {
        cfg->bjalign = (int)(v < 0 ? 0 : v);
    } else {
        return -1;
    }

    return 0;
}

/** Session.JData: {"Level":..,"Thread":..,"Chunks":[..]|"auto","ChunkIndex":..,"ChunkConst":..,"Shuffle":..,"CompressMin":..,"Align":..} */
void mcx_loadjdataopt(const jdata* opt, mcconfig* cfg) {
    if (!opt || !opt->is_object()) {
        return;
    }

    for (const auto& m : opt->members()) {
        std::string val;

        if (m.second.is_string()) {
            val = m.second.str();
        } else if (mcxj::isarray(&m.second)) {
            for (size_t i = 0; i < mcxj::len(&m.second); i++) {
                val += (i ? "x" : "") + std::to_string((long)mcxj::at(&m.second, i));
            }

            if (val.empty()) {
                val = "0";
            }
        } else {
            val = std::to_string((long)mcxj::num(&m.second));
        }

        if (mcx_setjdataopt(cfg, m.first, val)) {
            char msg[MAX_PATH_LENGTH];
            snprintf(msg, MAX_PATH_LENGTH, "unknown setting Session.JData.%s", m.first.c_str());
            MMC_ERROR(-1, msg);
        }
    }
}

/** decode a JData-annotated mesh array, or NULL if node is a plain JSON list */
template <typename T>
bool mmc_meshjdata(const jdata* node, T** data, int* ndim, uint* dims, std::string& type, mcconfig* cfg) {
    if (node == NULL || node->is_array()) {
        return false;
    }

    mcx_jdecode(node, (void**)data, ndim, dims, 2, type, cfg, 1);
    return true;
}

/**
 * One source field (Pos, Dir, Param1, Param2) of mmc: a row, or an Nsrc-row array whose rows
 * all go into cfg->srcdata (srcdata[0] mirrors the first source, extrasrclen counts all of them)
 */
void mmc_readsourcefield(const jdata* field, mcconfig* cfg, const char* path, size_t minlen, float4* first, size_t offset) {
    if (!field || !field->is_array()) {
        return;
    }

    const jdata* row = field;
    bool nested = (field->size() > 0 && (*field)[0].is_array());

    if (nested) {
        int nrows = (int)field->size();

        if (cfg->srcdata && cfg->extrasrclen != nrows) {
            MMC_ERROR(-1, "Length of sub-elements of Pos/Dir/Param1/Param2 must match");
        }

        if (cfg->srcdata == NULL) {
            cfg->extrasrclen = nrows;
        }

        row = &(*field)[0];
    }

    mcx_json_needrow(row, minlen, path);

    float* f = &(first->x);

    for (size_t i = 0; i < mcxj::len(row) && i < 4; i++) {
        f[i] = (float)mcxj::at(row, i);
    }

    if (cfg->extrasrclen <= 0) {
        return;
    }

    if (cfg->srcdata == NULL) {
        cfg->srcdata = (ExtraSrc*)calloc(sizeof(ExtraSrc), cfg->extrasrclen);
    }

    *(float4*)((char*)cfg->srcdata + offset) = *first;

    /* a single row (not an Nsrc-row array) is the first source only */
    for (int count = 1; nested && count < cfg->extrasrclen && count < (int)field->size(); count++) {
        const jdata* r = &(*field)[count];
        float* v = (float*)((char*)(cfg->srcdata + count) + offset);

        mcx_json_needrow(r, minlen, path);

        for (size_t i = 0; i < mcxj::len(r) && i < 4; i++) {
            v[i] = (float)mcxj::at(r, i);
        }
    }
}

/** a 4-number detector parameter row (Param1/Param2 of a wide-field detector) */
void mmc_readparam4(const jdata* v, float4* p) {
    if (mcxj::isarray(v) && mcxj::len(v) == 4) {
        p->x = mcxj::at(v, 0);
        p->y = mcxj::at(v, 1);
        p->z = mcxj::at(v, 2);
        p->w = mcxj::at(v, 3);
    }
}

int mcx_loadjson_doc(const jdata& rootdoc, mcconfig* cfg) {
    const jdata* root = &rootdoc;
    JsonInput J = {root};
    int i;

    const jdata* Mesh = mcxj::find(root, "Mesh");

    if (!Mesh) {
        Mesh = mcxj::find(root, "Shapes");
    }

    const jdata* Optode  = mcxj::find(root, "Optode");
    const jdata* Session = mcxj::find(root, "Session");
    const jdata* Forward = mcxj::find(root, "Forward");
    const jdata* Domain  = mcxj::find(root, "Domain");

    if (Mesh) {
        if (J.obj(Mesh, "MeshID", "Mesh.MeshID")) {
            strncpy(cfg->meshtag, J.needstr(Mesh, "MeshID", "Mesh.MeshID", ""), MAX_SESSION_LENGTH - 1);
        }

        int ndim;
        uint dims[3] = {1, 1, 1};
        std::string type;

        /* mesh nodes: rows of 3 numbers, or an N x 3 'single' JData array */
        const jdata* subitem = J.obj(Mesh, "MeshNode", "Mesh.MeshNode");

        if (subitem) {
            if (cfg->node) {
                free(cfg->node);
                cfg->node = NULL;
            }

            if (mmc_meshjdata(subitem, &cfg->node, &ndim, dims, type, cfg)) {
                if (type != "single" || ndim != 2 || dims[1] != 3) {
                    free(cfg->node);
                    cfg->node = NULL;
                    MMC_ERROR(-1, "Mesh.MeshNode JData-annotated array must be in the 'single' format");
                }

                cfg->nodenum = dims[0];
            } else {
                cfg->nodenum = (int)subitem->size();
                cfg->node = (FLOAT3*)malloc(sizeof(FLOAT3) * (cfg->nodenum > 0 ? cfg->nodenum : 1));

                for (i = 0; i < (int)cfg->nodenum; i++) {
                    const jdata* row = &(*subitem)[i];

                    if (mcxj::len(row) != 3 || !mcxj::isarray(row)) {
                        MMC_ERROR(-1, "Each element in MeshNode must have 3 numbers");
                    }

                    cfg->node[i].x = mcxj::at(row, 0);
                    cfg->node[i].y = mcxj::at(row, 1);
                    cfg->node[i].z = mcxj::at(row, 2);
                }
            }
        }

        /* elements: rows of 4 node indices and a label, or an N x 5 (or 11) 'int32' JData array */
        subitem = J.obj(Mesh, "MeshElem", "Mesh.MeshElem");

        if (subitem) {
            if (cfg->elem) {
                free(cfg->elem);
                cfg->elem = NULL;
            }

            if (mmc_meshjdata(subitem, &cfg->elem, &ndim, dims, type, cfg)) {
                if (type.find("int32") == std::string::npos || ndim != 2 || (dims[1] != 5 && dims[1] != 11)) {
                    free(cfg->elem);
                    cfg->elem = NULL;
                    MMC_ERROR(-1, "Mesh.MeshElem JData-annotated array must be in the 'int32' format");
                }

                cfg->elemnum = dims[0];
                cfg->elemlen = dims[1] - 1;
            } else {
                cfg->elemnum = (int)subitem->size();
                cfg->elemlen = (int)mcxj::len(mcxj::item(subitem, 0));
                cfg->elem = (int*)malloc(sizeof(int) * (cfg->elemnum * cfg->elemlen > 0 ? cfg->elemnum * cfg->elemlen : 1));

                for (i = 0; i < (int)cfg->elemnum; i++) {
                    const jdata* row = &(*subitem)[i];

                    if (mcxj::len(row) != 5 || !mcxj::isarray(row)) {
                        MMC_ERROR(-1, "Each element in MeshElem must have 5 integers");
                    }

                    for (int j = 0; j < 5; j++) {
                        cfg->elem[i * cfg->elemlen + j] = mcxj::iat(row, j);
                    }
                }

                cfg->elemlen--; /* cfg->elem holds one more column, the label, than mesh->elemlen */
            }
        }

        /* a surface-only mesh for OptiX: 5 columns, the 3 node indices (1-based) of each
           triangle, the label of the inner (back) side and that of the outer (front) side;
           the triangle normal, by the right-hand rule, points from the inner to the outer side */
        subitem = J.obj(Mesh, "MeshSurf", "Mesh.MeshSurf");

        if (subitem) {
            if (cfg->surf) {
                free(cfg->surf);
                cfg->surf = NULL;
            }

            if (mmc_meshjdata(subitem, &cfg->surf, &ndim, dims, type, cfg)) {
                if (type.find("int32") == std::string::npos || ndim != 2 || dims[1] != 5) {
                    free(cfg->surf);
                    cfg->surf = NULL;
                    MMC_ERROR(-1, "Mesh.MeshSurf JData-annotated array must be an N x 5 'int32' array");
                }

                cfg->surfnum = dims[0];
            } else {
                cfg->surfnum = (int)subitem->size();
                cfg->surf = (int*)malloc(sizeof(int) * (cfg->surfnum > 0 ? cfg->surfnum * 5 : 1));

                for (i = 0; i < (int)cfg->surfnum; i++) {
                    const jdata* row = &(*subitem)[i];

                    if (mcxj::len(row) != 5 || !mcxj::isarray(row)) {
                        MMC_ERROR(-1, "Each row in MeshSurf must have 5 integers: 3 node indices, the inner and the outer labels");
                    }

                    for (int j = 0; j < 5; j++) {
                        cfg->surf[i * 5 + j] = mcxj::iat(row, j);
                    }
                }
            }
        }

        /* implicit-MMC regions: per node (1 column, or a flat list), per edge (6) or per face (4) */
        subitem = J.obj(Mesh, "MeshROI", "Mesh.MeshROI");

        if (subitem) {
            if (cfg->roidata) {
                free(cfg->roidata);
                cfg->roidata = NULL;
            }

            if (mmc_meshjdata(subitem, &cfg->roidata, &ndim, dims, type, cfg)) {
                if (type != "single" || ndim > 2 || (ndim >= 2 && dims[1] != 6 && dims[1] != 4 && dims[1] != 1)) {
                    free(cfg->roidata);
                    cfg->roidata = NULL;
                    MMC_ERROR(-1, "Mesh.MeshROI JData-annotated array must be in the 'single' format");
                }

                if (ndim < 2) {
                    dims[1] = 1;
                }

                cfg->roidatalen = (size_t)dims[0] * MAX(dims[1], 1);
                cfg->roitype = (dims[1] == 6) ? rtEdge : ((ndim == 1 || dims[0] == 1 || dims[1] == 1) ? rtNode : (dims[1] == 4 ? rtFace : rtNone));
                cfg->implicit = (cfg->roitype != rtNone) + (cfg->roitype == rtFace);
            } else {
                int rowlen = (int)subitem->size(), collen;
                bool nested = (rowlen > 0 && (*subitem)[0].is_array());

                if (nested) {
                    collen = (int)(*subitem)[0].size();
                } else {  /* a flat list of per-node values is a single row */
                    collen = rowlen;
                    rowlen = 1;
                }

                cfg->roitype = (collen == 6) ? rtEdge : ((collen == 1 || rowlen == 1) ? rtNode : (collen == 4 ? rtFace : rtNone));
                cfg->roidata = (float*)malloc(sizeof(float) * (rowlen * collen > 0 ? rowlen * collen : 1));
                cfg->roidatalen = (size_t)rowlen * collen;
                cfg->implicit = (cfg->roitype != rtNone) + (cfg->roitype == rtFace);

                for (i = 0; i < rowlen; i++) {
                    const jdata* row = nested ? &(*subitem)[i] : subitem;

                    if ((int)mcxj::len(row) != collen) {
                        MMC_ERROR(-1, "Each element in MeshROI must have the same length");
                    }

                    for (int j = 0; j < collen; j++) {
                        cfg->roidata[i * collen + j] = mcxj::at(row, j);
                    }
                }
            }
        }

        /* edge/node iMMC primitives not tied to the mesh, rows {Ax,Ay,Az, Bx,By,Bz, r} (B == A: a sphere) */
        subitem = J.obj(Mesh, "MeshROIPrim", "Mesh.MeshROIPrim");

        if (subitem) {
            int rowlen = (int)mcxj::len(subitem);

            if (!subitem->is_array() || rowlen == 0 || !(*subitem)[0].is_array() || cfg->implicit == 2) {
                MMC_ERROR(-1, "Mesh.MeshROIPrim must be an Nx7 array {Ax,Ay,Az, Bx,By,Bz, r} and can not be combined with a face MeshROI");
            }

            free(cfg->roiprim);
            cfg->roiprim = (float*)malloc(sizeof(float) * 7 * rowlen);
            cfg->nroiprim = rowlen;
            cfg->implicit = 1;

            for (i = 0; i < rowlen; i++) {
                const jdata* row = &(*subitem)[i];

                if (mcxj::len(row) != 7) {
                    MMC_ERROR(-1, "Each row of Mesh.MeshROIPrim must have 7 numbers {Ax,Ay,Az, Bx,By,Bz, r}");
                }

                for (int j = 0; j < 7; j++) {
                    cfg->roiprim[i * 7 + j] = mcxj::at(row, j);
                }
            }
        }

        /* a surface-only mesh has no elements; OptiX then finds the initial medium by tracing a ray from the source */
        if (cfg->surfnum > 0 && !J.obj(Mesh, "InitElem", "Mesh.InitElem")) {
            cfg->e0 = -1;
        } else if (cfg->e0 > 0 && !J.obj(Mesh, "InitElem", "Mesh.InitElem")) {
            /* keep the InitElem of an earlier input, such as -f before a partial --json */
        } else {
            const jdata* e0 = J.obj(Mesh, "InitElem", "Mesh.InitElem");

            if (e0 == NULL) {
                MMC_ERROR(-1, "InitElem must be given");
            }

            cfg->e0 = mcxj::inum(e0);
        }

        if (!flagset['u']) {
            cfg->unitinmm = J.num(Mesh, "LengthUnit", "Mesh.LengthUnit", 1.0);
        }
    }

    if (Domain) {
        const jdata* meds = J.obj(Domain, "Media", "Domain.Media");

        if (meds && mcxj::len(meds) > 0) {
            cfg->medianum = (int)mcxj::len(meds);

            if (cfg->prop) {
                free(cfg->prop);
            }

            cfg->prop = (medium*)malloc(sizeof(medium) * cfg->medianum);

            for (i = 0; i < cfg->medianum; i++) {
                const jdata* med = mcxj::item(meds, i);

                if (med && med->is_object()) {
                    const char* need[] = {"mua", "mus", "g", "n"};
                    const char* msg[] = {"You must specify absorption coeff, default in 1/mm", "You must specify scattering coeff, default in 1/mm",
                                         "You must specify anisotropy [0-1]", "You must specify refractive index"
                                        };
                    float* f[] = {&cfg->prop[i].mua, &cfg->prop[i].mus, &cfg->prop[i].g, &cfg->prop[i].n};

                    for (int k = 0; k < 4; k++) {
                        const jdata* v = mcxj::find(med, need[k]);

                        if (v == NULL) {
                            MMC_ERROR(-1, msg[k]);
                        }

                        *f[k] = (float)mcxj::num(v);
                    }
                } else if (mcxj::isarray(med)) {
                    mcx_json_needrow(med, 4, "each Domain.Media row");
                    cfg->prop[i].mua = mcxj::at(med, 0);
                    cfg->prop[i].mus = mcxj::at(med, 1);
                    cfg->prop[i].g = mcxj::at(med, 2);
                    cfg->prop[i].n = mcxj::at(med, 3);
                } else {
                    MMC_ERROR(-1, "Session.Media must be either an array of objects or array of 4-elem numerical arrays");
                }
            }
        }

        const jdata* val = J.obj(Domain, "Step", "Domain.Step");

        if (val) {
            if (mcxj::len(val) >= 1) {
                cfg->steps.x = mcxj::at(val, 0);
                cfg->steps.y = cfg->steps.x;
                cfg->steps.z = cfg->steps.x;
            } else {
                MMC_ERROR(-1, "Domain::Step has incorrect element numbers");
            }
        }

        if (!flagset['u']) {
            cfg->unitinmm = J.num(Domain, "LengthUnit", "Domain.LengthUnit", 1.0);
        }
    }

    if (Optode) {
        const jdata* src = J.obj(Optode, "Source", "Optode.Source");

        if (src) {
            mmc_readsourcefield(J.obj(src, "Pos", "Optode.Source.Pos"), cfg, "Optode.Source.Pos", 3, &cfg->srcpos, offsetof(ExtraSrc, srcpos));
            mmc_readsourcefield(J.obj(src, "Dir", "Optode.Source.Dir"), cfg, "Optode.Source.Dir", 3, &cfg->srcdir, offsetof(ExtraSrc, srcdir));

            if (J.obj(src, "Type", "Optode.Source.Type")) {
                cfg->srctype = mcx_keylookup((char*)J.needstr(src, "Type", "Optode.Source.Type", "pencil"), srctypeid);

                if (cfg->srctype == -1) {
                    MMC_ERROR(-6, "the specified source type is not supported");
                }
            }

            if (J.obj(src, "ID", "Optode.Source.ID")) {
                cfg->srcid = J.inum(src, "ID", "Optode.Source.ID", cfg->srcid);
            }

            mmc_readsourcefield(J.obj(src, "Param1", "Optode.Source.Param1"), cfg, "Optode.Source.Param1", 1, &cfg->srcparam1, offsetof(ExtraSrc, srcparam1));
            mmc_readsourcefield(J.obj(src, "Param2", "Optode.Source.Param2"), cfg, "Optode.Source.Param2", 1, &cfg->srcparam2, offsetof(ExtraSrc, srcparam2));

            /* the number of patterns sharing the photons, which mcx_savejdata writes; a 3-D
               JData pattern below also gives it as its first dimension */
            if (J.obj(src, "SrcNum", "Optode.Source.SrcNum")) {
                cfg->srcnum = J.inum(src, "SrcNum", "Optode.Source.SrcNum", cfg->srcnum);

                if (cfg->srcnum < 1 || cfg->srcnum > 1000000) {
                    MMC_ERROR(-1, "Optode.Source.SrcNum (the number of patterns) must be between 1 and 1000000");
                }
            }

            const jdata* subitem = J.obj(src, "Pattern", "Optode.Source.Pattern");

            if (subitem) {
                if (subitem->is_ndarray() || J.obj(subitem, "_ArrayZipData_", "Optode.Source.Pattern._ArrayZipData_") || mcxj::find(subitem, "_ArrayData_")) {
                    int ndim;
                    uint dims[3] = {1, 1, 1};
                    std::string type;

                    mcx_jdecode(subitem, (void**)&cfg->srcpattern, &ndim, dims, 3, type, cfg, 1);

                    if (type != "single") {
                        free(cfg->srcpattern);
                        cfg->srcpattern = NULL;
                        MMC_ERROR(-1, "Optode.Source.Pattern JData-annotated array must be in the 'single' format");
                    }

                    srcpatternlen = (size_t)dims[0] * dims[1] * dims[2];

                    if (ndim == 3 && dims[2] > 1 && dims[0] > 1 && cfg->srctype == MCX_SRC_PATTERN) {
                        cfg->srcnum = dims[0];
                    }

                    /* the JData array is row-major, the source patterns are used in column-major order */
                    mcx_convertrow2col(cfg->srcpattern, (uint3*)dims);
                } else {
                    int nx = J.inum(subitem, "Nx", "Optode.Source.Pattern.Nx", 0);
                    int ny = J.inum(subitem, "Ny", "Optode.Source.Pattern.Ny", 0);
                    int nz = J.inum(subitem, "Nz", "Optode.Source.Pattern.Nz", 1);

                    if (nx > 0 && ny > 0 && nz > 0 && (double)nx * ny * nz * cfg->srcnum < 2147483647.0) {
                        const jdata* pat = J.obj(subitem, "Data", "Optode.Source.Pattern.Data");
                        size_t total = (size_t)nx * ny * nz * cfg->srcnum;

                        if (mcxj::isarray(pat) && mcxj::len(pat) > 0) {
                            if (cfg->srcpattern) {
                                free(cfg->srcpattern);
                            }

                            size_t n = pat->is_ndarray() ? (size_t)pat->nd().numel() : pat->size();
                            cfg->srcpattern = (float*)calloc(total, sizeof(float));
                            srcpatternlen = total;

                            if (n < total) {
                                MMC_ERROR(-1, "Incomplete pattern data");
                            }

                            for (size_t k = 0; k < total; k++) {
                                cfg->srcpattern[k] = mcxj::at(pat, k);
                            }
                        } else if (mcxj::str(pat)) {    /* a file name; any other type leaves the pattern empty */
                            FILE* fid = fopen(mcxj::str(pat), "rb");

                            if (fid != NULL) {
                                if (cfg->srcpattern) {
                                    free(cfg->srcpattern);
                                }

                                cfg->srcpattern = (float*)calloc(total, sizeof(float));

                                if (fread((void*)cfg->srcpattern, sizeof(float) * total, 1, fid) != 1) {
                                    fclose(fid);
                                    MMC_ERROR(-1, "Fail to read pattern input file");
                                }

                                srcpatternlen = total;
                                fclose(fid);
                            }
                        }
                    }
                }
            }
        }

        const jdata* dets = J.obj(Optode, "Detector", "Optode.Detector");

        if (dets) {
            const jdata* posrows = dets->is_object() ? J.obj(dets, "Pos", "Optode.Detector.Pos") : NULL;

            if (posrows && posrows->is_array() && posrows->size() > 0) {
                /* a single object: {"Pos":[x,y,z(,r)],"R":r} for one detector, or
                   {"Pos":[[x,y,z(,r)],...],"R":r} for one detector per row sharing R */
                const jdata* rad = J.obj(dets, "R", "Optode.Detector.R");
                bool rows = (*posrows)[0].is_array();
                cfg->detnum = rows ? (int)posrows->size() : 1;
                cfg->detpos = (float4*)calloc(cfg->detnum, sizeof(float4));

                for (i = 0; i < cfg->detnum; i++) {
                    const jdata* row = rows ? &(*posrows)[i] : posrows;

                    if (mcxj::len(row) < 3) {
                        MMC_ERROR(-1, "Optode.Detector.Pos must have at least 3 elements per detector");
                    }

                    cfg->detpos[i].x = mcxj::at(row, 0);
                    cfg->detpos[i].y = mcxj::at(row, 1);
                    cfg->detpos[i].z = mcxj::at(row, 2);
                    cfg->detpos[i].w = (mcxj::len(row) > 3) ? mcxj::at(row, 3) : (rad ? mcxj::num(rad) : 0.f);
                }
            } else if (dets->is_array() && dets->size() > 0) {
                cfg->detnum = (int)dets->size();
                cfg->detpos = (float4*)calloc(cfg->detnum, sizeof(float4));

                for (i = 0; i < cfg->detnum; i++) {
                    const jdata* det = &(*dets)[i];
                    const jdata* pos = det, *rad = NULL;
                    double r = 0;
                    bool hasr = false;

                    if (det->is_object()) { /* {"Pos":[..],"R":r,"Dir":[..]}; may carry more than 2 fields */
                        rad = J.obj(det, "R", "Optode.Detector.R");
                        pos = J.obj(det, "Pos", "Optode.Detector.Pos");
                    } else if (mcxj::len(det) >= 4) { /* [x,y,z,r] */
                        r = mcxj::at(det, 3);
                        hasr = true;
                    }

                    if (pos && mcxj::len(pos) >= 3) {
                        mcx_json_needrow(pos, 3, "Optode.Detector.Pos");
                        cfg->detpos[i].x = mcxj::at(pos, 0);
                        cfg->detpos[i].y = mcxj::at(pos, 1);
                        cfg->detpos[i].z = mcxj::at(pos, 2);
                    } else {
                        MMC_ERROR(-1, "Optode.Detector.Pos must have at least 3 elements per detector");
                    }

                    if (rad) {
                        cfg->detpos[i].w = mcxj::num(rad);
                    } else if (hasr) {
                        cfg->detpos[i].w = r;
                    }
                }
            }

            /* the wide-field detector parameters belong to the (first) detector object */
            const jdata* detobj = dets->is_object() ? dets : ((dets->is_array() && dets->size() > 0 && (*dets)[0].is_object()) ? &(*dets)[0] : NULL);

            if (detobj) {
                mmc_readparam4(J.obj(detobj, "Param1", "Optode.Detector.Param1"), &cfg->detparam1);
                mmc_readparam4(J.obj(detobj, "Param2", "Optode.Detector.Param2"), &cfg->detparam2);
            }
        }
    }

    if (Session) {
        char val[2] = {'\0', '\0'};

        if (!flagset['E']) {
            cfg->seed = J.inum(Session, "RNGSeed", "Session.RNGSeed", -1);
        }

        if (!flagset['n']) {
            cfg->nphoton = J.inum(Session, "Photons", "Session.Photons", 0);
        }

        if (cfg->session[0] == '\0') {
            strncpy(cfg->session, J.needstr(Session, "ID", "Session.ID", "default"), MAX_SESSION_LENGTH - 1);
        }

        /* the flags are numbers or booleans */
        struct {
            char flag;
            const char* id, *idfull;
            char* field;
        } flags[] = {{'b', "DoMismatch", "Session.DoMismatch", &cfg->isreflect}, {'S', "DoSaveVolume", "Session.DoSaveVolume", &cfg->issave2pt},
            {'U', "DoNormalize", "Session.DoNormalize", &cfg->isnormalized}, {'d', "DoPartialPath", "Session.DoPartialPath", &cfg->issavedet},
            {'V', "DoSpecular", "Session.DoSpecular", &cfg->isspecular}, {'m', "DoDCS", "Session.DoDCS", &cfg->ismomentum},
            {'x', "DoSaveExit", "Session.DoSaveExit", &cfg->issaveexit}, {'q', "DoSaveSeed", "Session.DoSaveSeed", &cfg->issaveseed},
            {'C', "BasisOrder", "Session.BasisOrder", &cfg->basisorder}
        };

        for (size_t k = 0; k < sizeof(flags) / sizeof(flags[0]); k++) {
            if (!flagset[(int)flags[k].flag]) {
                *flags[k].field = J.inum(Session, flags[k].id, flags[k].idfull, *flags[k].field);
            }
        }

        if (!flagset['F']) {
            cfg->outputformat = mcx_keylookup((char*)J.needstr(Session, "OutputFormat", "Session.OutputFormat", "ascii"), outputformat);
        }

        if (cfg->outputformat < 0) {
            MMC_ERROR(-2, "the specified output format is not recognized");
        }

        if (!flagset['D']) {
            const jdata* v = J.obj(Session, "DebugFlag", "Session.DebugFlag");
            cfg->debuglevel = (v && !v->is_string()) ? mcxj::inum(v) : mcx_parsedebugopt((char*)(v ? mcxj::str(v) : ""), debugflag);
        }

        if (!flagset['M']) {
            char curmethod[2] = {raytracing[(int)cfg->method], '\0'};
            val[0] = J.needstr(Session, "RayTracer", "Session.RayTracer", curmethod)[0];

            if (mcx_lookupindex(val, raytracing)) {
                MMC_ERROR(-2, "the specified ray-tracing method is not recognized");
            }

            cfg->method = val[0];
        }

        if (!flagset['O']) {
            /* the letter of mcx -O, or the name mcxlab/pmcx/mmclab/pmmc use for it ("flux", "adjoint_mus", ...) */
            const char* typenames[] = {"flux", "fluence", "energy", "jacobian", "wl", "wp", "rf", "rfmus",
                                       "adjoint", "adjoint_dcoeff", "adjoint_mus", "adjoint_musp", "adjoint_mua_d", "adjoint_mua_musp", ""
                                      };
            const char typeletters[] = "xfejlprsaduvwq";
            const jdata* otype = J.obj(Session, "OutputType", "Session.OutputType");
            /* an index until the command line is parsed, a letter after a first load */
            char curtype[2] = {((size_t)cfg->outputtype < strlen(outputtype)) ? outputtype[(int)cfg->outputtype] : (char)cfg->outputtype, '\0'};
            const char* typestr = (otype == NULL) ? curtype : mcxj::str(otype);

            if (typestr == NULL) {
                MMC_ERROR(-2, "Session.OutputType must be a string");
            }

            if (strlen(typestr) > 1) {
                int typeidx = mcx_keylookup((char*)typestr, typenames);

                if (typeidx < 0) {
                    MMC_ERROR(-2, "the specified output data type is not recognized");
                }

                val[0] = typeletters[typeidx];
            } else {
                val[0] = typestr[0];
            }

            if (mcx_lookupindex(val, outputtype)) {
                MMC_ERROR(-2, "the specified output data type is not recognized");
            }

            cfg->outputtype = val[0];
        }

        const jdata* ck = J.obj(Session, "Checkpoints", "Session.Checkpoints");

        if (ck) {
            int num = MIN((int)mcxj::len(ck), MAX_CHECKPOINT);

            for (i = 0; i < num; i++) {
                cfg->checkpt[i] = mcxj::iat(ck, i);
            }
        }

        /* the compression of saved arrays (-Z) and its JData settings (--jdata) */
        if (!flagset['Z'] && J.obj(Session, "ZipType", "Session.ZipType")) {
            int zipid = mcx_keylookup((char*)J.needstr(Session, "ZipType", "Session.ZipType", "zlib"), zipformat);

            if (zipid < 0 || !mcx_hascodec(zipformat[zipid])) {
                MMC_ERROR(-2, "Session.ZipType names a compression method this mmc does not have");
            }

            cfg->zipid = zipid;
        }

        mcx_loadjdataopt(J.obj(Session, "JData", "Session.JData"), cfg);
    }

    if (Forward) {
        /* missing keys keep the current values, so that a partial --json fragment does not reset them */
        cfg->tstart = J.num(Forward, "T0", "Forward.T0", cfg->tstart);
        cfg->tend  = J.num(Forward, "T1", "Forward.T1", cfg->tend);
        cfg->tstep = J.num(Forward, "Dt", "Forward.Dt", cfg->tstep);
        cfg->nout = J.num(Forward, "N0", "Forward.N0", cfg->nout);
        cfg->omega = J.num(Forward, "Omega", "Forward.Omega", cfg->omega);

        if (cfg->tstart > cfg->tend || !(cfg->tstep > 0.f)) {
            MMC_ERROR(-9, "incorrect time gate settings");
        }

        if (!((cfg->tend - cfg->tstart) / cfg->tstep < 1e6)) {
            MMC_ERROR(-9, "too many time gates: (T1-T0)/Dt must be below one million");
        }

        cfg->maxgate = (int)((cfg->tend - cfg->tstart) / cfg->tstep + 0.5);
    }

    /* detector directions (adjoint mode): Optode.Detector.Dir rows, or a Dir in each detector object */
    {
        const jdata* dets = Optode ? J.obj(Optode, "Detector", "Optode.Detector") : NULL;
        const jdata* ddir = (dets && dets->is_object()) ? J.obj(dets, "Dir", "Optode.Detector.Dir") : NULL;

        if (ddir && cfg->detnum > 0) {
            bool rows = (mcxj::len(ddir) > 0 && ddir->is_array() && (*ddir)[0].is_array());
            cfg->detdir = (float4*)calloc(cfg->detnum, sizeof(float4));

            for (int di = 0; di < cfg->detnum; di++) {
                /* one Dir row per detector, or a single [x,y,z] row for one detector object */
                const jdata* d = rows ? mcxj::item(ddir, di) : (di == 0 ? ddir : NULL);
                size_t n = mcxj::len(d);
                float* f = &cfg->detdir[di].x;

                for (size_t k = 0; k < n && k < 4; k++) {
                    f[k] = mcxj::at(d, k); /* w: nan isotropic, "-_Inf_" Lambertian */
                }
            }
        } else if (dets && dets->is_array() && cfg->detnum > 0) {
            /* a "Dir" given in each detector object, {"Pos":[..],"R":r,"Dir":[..]}, as mcx reads it */
            for (int di = 0; di < cfg->detnum && di < (int)dets->size(); di++) {
                const jdata* det = &(*dets)[di];
                const jdata* d = det->is_object() ? mcxj::find(det, "Dir") : NULL;

                if (mcxj::isarray(d) && mcxj::len(d) >= 3) {
                    if (cfg->detdir == NULL) {
                        cfg->detdir = (float4*)calloc(cfg->detnum, sizeof(float4));
                    }

                    float* f = &cfg->detdir[di].x;

                    for (size_t k = 0; k < mcxj::len(d) && k < 4; k++) {
                        f[k] = mcxj::at(d, k);
                    }
                }
            }
        }
    }

    /* adjoint Jacobian channels: [[srcid,detid,...],...], 1-based; extra columns are ignored */
    if (Optode) {
        const jdata* sdmap = J.obj(Optode, "SDMap", "Optode.SDMap");

        if (sdmap) {
            if (!sdmap->is_array() || sdmap->size() == 0) {
                MMC_ERROR(-1, "Optode.SDMap must be a non-empty array of [srcid, detid] arrays");
            }

            if (cfg->sdmap) {
                free(cfg->sdmap);
            }

            cfg->sdmaplen = (unsigned int)sdmap->size();
            cfg->sdmap = (unsigned int*)malloc(sizeof(unsigned int) * 2 * cfg->sdmaplen);

            for (unsigned int ir = 0; ir < cfg->sdmaplen; ir++) {
                const jdata* row = &(*sdmap)[ir];

                if (!mcxj::isarray(row) || mcxj::len(row) < 2) {
                    MMC_ERROR(-1, "each row of Optode.SDMap must be an array of at least 2 numbers");
                }

                if (mcxj::at(row, 0) < 1 || mcxj::at(row, 1) < 1) {
                    MMC_ERROR(-1, "Optode.SDMap source and detector indices start from 1");
                }

                cfg->sdmap[ir << 1] = (unsigned int)mcxj::at(row, 0) - 1;
                cfg->sdmap[(ir << 1) + 1] = (unsigned int)mcxj::at(row, 1) - 1;
            }
        }
    }

    if (cfg->meshtag[0] == '\0' && cfg->nodenum == 0) {
        MMC_ERROR(-1, "You must specify mesh files");
    }

    if (cfg->e0 == 0) {
        MMC_ERROR(-1, "InitElem must be given");
    }

    if (cfg->isdumpjson == 3) {
        mcx_savejdata(cfg->jsonfile, cfg);
        exit(0);
    }

    return 0;
}

} // namespace

/** @brief Parse JSON text; NULL if it is not valid (no message). Release it with mcx_jsonfree */

void* mcx_jsonparse(const char* text) {
    return text ? mcx_jparse(text, false) : NULL;
}

void mcx_jsonfree(void* root) {
    delete (jdata*)root;
}

/** @brief Read the settings of a parsed JSON input (mcx_jsonparse) into cfg */

int mcx_loadjson(void* root, mcconfig* cfg) {
    return root ? mcx_loadjson_doc(*(const jdata*)root, cfg) : 1;
}

/** @brief Parse a JSON input text and read its settings; 1 if the text is not valid JSON (the text around the error is printed) */

int mcx_loadfromjson(char* jbuf, mcconfig* cfg) {
    jdata* root = mcx_jparse(jbuf, true);

    if (root == NULL) {
        return 1;
    }

    try {
        mcx_loadjson_doc(*root, cfg);
    } catch (const jdai::Error& e) {
        delete root;
        MMC_ERROR(-9, e.what());
    }

    delete root;
    return 0;
}

int mcx_parsejdataopt(const char* opt, mcconfig* cfg) {
    std::string s(opt ? opt : "");
    size_t p = 0;

    while (p < s.size()) {
        size_t e = s.find(',', p);
        std::string kv = s.substr(p, e == std::string::npos ? std::string::npos : e - p);
        size_t eq = kv.find('=');

        if (!kv.empty()) {
            if (eq == std::string::npos || mcx_setjdataopt(cfg, kv.substr(0, eq), kv.substr(eq + 1))) {
                return -1;
            }
        }

        if (e == std::string::npos) {
            break;
        }

        p = e + 1;
    }

    return 0;
}

int mcx_hascodec(const char* name) {
    return name && jdai::codec::has_method(name);
}

/** @brief List the documents of a NeuroJSON.io reply ({"docs":[...]} or {"rows":[...]}); returns their number */

int mcx_printnetlist(const char* jbuf) {
    jdata* root = jbuf ? mcx_jparse(jbuf, false) : NULL;
    const jdata* docs = root ? mcxj::find(root, "docs") : NULL;

    if (docs == NULL && root) {
        docs = mcxj::find(root, "rows");
    }

    if (docs == NULL || !docs->is_array()) {
        delete root;
        MMC_ERROR(-1, jbuf ? jbuf : "no reply from NeuroJSON.io");
        return 0;
    }

    int doclen = (int)docs->size();
    printf("Downloading %d simulations from NeuroJSON.io (https://neurojson.org/db/mmc)\n", doclen - 1);

    for (int j = 0; j < doclen; j++) {
        const jdata* doc = &(*docs)[j];
        const char* docid = mcxj::str(mcxj::find(doc, "_id"));

        if (docid == NULL) {
            docid = mcxj::str(mcxj::find(doc, "id"));
        }

        if (docid && docid[0] != '_' && docid[0] != '.') {
            printf("\t%s\n", docid);
        }
    }

    delete root;
    return doclen;
}

/*==============================================================================
  Output: JNIfTI volumes and Jacobians, detected photons, --dumpjson
==============================================================================*/

namespace {

const char* mmc_outputdesc(int type) {
    static const char* typestr[] = {
        "MMC volumetric output: Fluence rate (W/mm^2)",
        "MMC volumetric output: Fluence (J/mm^2)",
        "MMC volumetric output: Energy deposit (J)",
        "MMC volumetric output: Jacobian for mua (J/mm)",
        "MMC volumetric output: Weighted path length",
        "MMC volumetric output: Weighted scattering count",
        "MMC volumetric output: Frequency-domain (RF) output, real and imaginary parts",
        "MMC volumetric output: RF Jacobian for mus, real and imaginary parts",
        "MMC volumetric output: Adjoint Jacobian for mua",
        "MMC volumetric output: Adjoint Jacobian for the diffusion coefficient D",
        "MMC volumetric output: Adjoint Jacobian for mus",
        "MMC volumetric output: Adjoint Jacobian for mus'",
        "MMC volumetric output: Adjoint Jacobians for mua and D",
        "MMC volumetric output: Adjoint Jacobians for mua and mus'"
    };

    if (type < 0 || type >= (int)(sizeof(typestr) / sizeof(typestr[0]))) {
        return "MMC volumetric output";
    }

    return typestr[type];
}

/** a JNIfTI document of a volume or nodal/elemental output: _DataInfo_, NIFTIHeader and NIFTIData */
void mmc_savejnifti(void* vol, int ndim, uint* dims, float* voxelsize, char* name, int isfloat, int iscol, int elemsize, int isbjd, mcconfig* cfg) {
    char fname[MAX_FULL_PATH] = {'\0'};
    std::vector<uint64_t> shape(dims, dims + ndim);
    size_t rawbytes = elemsize;
    const char* dtype = (elemsize == 8) ? "double" : (isfloat ? "single" : "uint32");
    jdata root = jdata::object(), info = jdata::object(), hdr = jdata::object();

    for (int i = 0; i < ndim; i++) {
        rawbytes *= dims[i];
    }

    info["JNIFTIVersion"] = "0.5";
    info["Comment"] = "Created by MMC (http://mcx.space/mmc)";
    info["AnnotationFormat"] = "https://neurojson.org/jnifti/draft1";
    info["SerialFormat"] = isbjd ? "https://neurojson.org/bjdata/draft4" : "https://json.org";
    info["Parser"] = jdata::object();
    info["Parser"]["Python"] = mcx_strlist({"https://pypi.org/project/jdata", "https://pypi.org/project/bjdata"});
    info["Parser"]["MATLAB"] = mcx_strlist({"https://github.com/NeuroJSON/jnifty", "https://github.com/NeuroJSON/jsonlab"});
    info["Parser"]["JavaScript"] = mcx_strlist({"https://www.npmjs.com/package/jda", "https://www.npmjs.com/package/bjd"});
    info["Parser"]["CPP"] = "https://github.com/NeuroJSON/jdai";
    info["Parser"]["C"] = "https://github.com/NeuroJSON/jdai";

    hdr["NIIHeaderSize"] = (uint16_t)348;
    hdr["Dim"] = mcx_intlist(dims, ndim);
    hdr["Param1"] = (uint8_t)0;
    hdr["Param2"] = (uint8_t)0;
    hdr["Param3"] = (uint8_t)0;
    hdr["Intent"] = (uint8_t)0;
    hdr["DataType"] = dtype;
    hdr["BitDepth"] = (uint8_t)(elemsize * 8);
    hdr["FirstSliceID"] = (uint8_t)0;
    hdr["VoxelSize"] = mcx_floatlist(voxelsize, ndim);
    hdr["Orientation"] = jdata::object();
    hdr["Orientation"]["x"] = "r";
    hdr["Orientation"]["y"] = "a";
    hdr["Orientation"]["z"] = "s";
    hdr["ScaleSlope"] = (uint8_t)1;
    hdr["ScaleOffset"] = (uint8_t)0;
    hdr["LastSliceID"] = (uint32_t)cfg->maxgate;
    hdr["SliceType"] = (uint8_t)1;
    hdr["Unit"] = jdata::object();
    hdr["Unit"]["L"] = "mm";
    hdr["Unit"]["T"] = "s";
    hdr["MaxIntensity"] = (uint32_t)1;
    hdr["MinIntensity"] = (uint32_t)0;
    hdr["SliceTime"] = (uint8_t)0;
    hdr["TimeOffset"] = (uint8_t)0;
    hdr["Description"] = mmc_outputdesc(cfg->outputtype);
    hdr["AuxFile"] = "";
    hdr["QForm"] = (uint8_t)0;
    hdr["SForm"] = (uint8_t)1;
    hdr["Quatern"] = jdata::object();
    hdr["Quatern"]["b"] = (uint8_t)0;
    hdr["Quatern"]["c"] = (uint8_t)0;
    hdr["Quatern"]["d"] = (uint8_t)0;
    hdr["QuaternOffset"] = jdata::object();
    hdr["QuaternOffset"]["x"] = (uint8_t)0;
    hdr["QuaternOffset"]["y"] = (uint8_t)0;
    hdr["QuaternOffset"]["z"] = (uint8_t)0;
    {
        int affine[] = {0, 0, 1, 0, 0, 0};
        jdata aff = jdata::array();
        aff.push_back(mcx_intlist(affine + 2, 4));
        aff.push_back(mcx_intlist(affine + 1, 4));
        aff.push_back(mcx_intlist(affine, 4));
        hdr["Affine"] = aff;
    }
    hdr["Name"] = cfg->session;
    hdr["NIIFormat"] = "jnifti";

    root["_DataInfo_"] = info;
    root["NIFTIHeader"] = hdr;
    root["NIFTIData"] = mcx_ndarray(vol, mcx_dtype(dtype), shape, iscol != 0);

    snprintf(fname, MAX_FULL_PATH, "%s.%s", name, isbjd ? "bnii" : "jnii");
    mcx_jsave(root, fname, mcx_saveopt(cfg, isbjd != 0, true), false, rawbytes, cfg);
}

/** the detected photon (or trajectory) document of the .jdt/.jdb files */
void mmc_savedetfile(float* ppath, void* seeds, uint count, int doappend, int isbjd, mcconfig* cfg) {
    char fhistory[MAX_FULL_PATH];
    int col = 0;
    size_t rawbytes = 0;
    std::vector<std::vector<uint32_t> > keep; /* the buffers the arrays point to, alive until saved */
    jdata root = jdata::object(), obj = jdata::object(), hdr = jdata::object();

    hdr["Version"] = (uint32_t)cfg->his.version;
    hdr["MediaNum"] = (uint32_t)cfg->his.maxmedia;
    hdr["DetNum"] = (uint32_t)cfg->his.detnum;
    hdr["ColumnNum"] = (uint32_t)cfg->his.colcount;
    hdr["TotalPhoton"] = (uint32_t)cfg->his.totalphoton;
    hdr["DetectedPhoton"] = (uint32_t)count;
    hdr["SavedPhoton"] = (uint32_t)cfg->his.savedphoton;
    hdr["LengthUnit"] = (float)cfg->his.unitinmm;
    hdr["SeedByte"] = (uint32_t)cfg->his.seedbyte;
    hdr["Normalizer"] = (float)cfg->his.normalizer;
    hdr["Repeat"] = (int32_t)cfg->his.respin;
    hdr["SrcNum"] = (uint32_t)cfg->his.srcnum;
    hdr["SaveDetFlag"] = (uint32_t)cfg->his.savedetflag;

    jdata media = jdata::array();

    for (int i = 0; i < cfg->medianum; i++) {
        jdata m = jdata::object();
        m["mua"] = (float)(cfg->prop[i].mua / cfg->unitinmm);
        m["mus"] = (float)(cfg->prop[i].mus / cfg->unitinmm);
        m["g"] = (float)cfg->prop[i].g;
        m["n"] = (float)cfg->prop[i].n;
        media.push_back(m);
    }

    hdr["Media"] = media;
    obj["Info"] = hdr;

    /* one column group of the records as a count x ncol array; uint32 columns hold
       float-converted integers, or the record's bits as they are (rawbits) */
    auto addcolumns = [&](jdata & dat, const char* dname, int ncol, bool isuint, bool rawbits, bool splitsrc) {
        keep.push_back(std::vector<uint32_t>((size_t)count * ncol));
        uint32_t* buf = keep.back().data();

        for (uint i = 0; i < count; i++)
            for (int j = 0; j < ncol; j++) {
                float v = ppath[(size_t)i * cfg->his.colcount + col + j];

                if (!isuint || rawbits) {
                    memcpy(buf + (size_t)i * ncol + j, &v, sizeof(float));
                } else {
                    buf[(size_t)i * ncol + j] = (uint32_t)v;
                }
            }

        std::vector<uint64_t> dims = {count, (uint64_t)ncol};

        if (splitsrc) { /* the source slot id (1-based) is packed in the upper 16 bits of detid */
            keep.push_back(std::vector<uint32_t>((size_t)count * ncol));
            uint32_t* srcid = keep.back().data();

            for (size_t k = 0; k < (size_t)count * ncol; k++) {
                srcid[k] = buf[k] >> 16;
                buf[k] &= 0xFFFF;
            }

            dat["srcid"] = mcx_ndarray(srcid, jdai::DType::UInt32, dims, false);
            rawbytes += (size_t)count * ncol * 4;
        }

        dat[dname] = mcx_ndarray(buf, isuint ? jdai::DType::UInt32 : jdai::DType::Single, dims, false);
        rawbytes += (size_t)count * ncol * 4;
        col += ncol;
    };

    bool istraj = (cfg->his.detected == 0 && cfg->his.savedphoton);
    jdata dat = jdata::object();

    if (istraj) {
        const int colnum[] = {1, 3, 1};
        const bool isuint[] = {true, false, false};
        const char* dname[] = {"photonid", "p", "w0"};

        /* the photon id is stored as it is in the float records */
        for (int id = 0; id < 3; id++) {
            addcolumns(dat, dname[id], colnum[id], isuint[id], true, false);
        }
    } else {
        const int colnum[] = {1, (int)cfg->his.maxmedia, (int)cfg->his.maxmedia, (int)cfg->his.maxmedia, 3, 3, 1};
        const bool isuint[] = {true, true, false, false, false, false, false};
        const char* dname[] = {"detid", "nscat", "ppath", "mom", "p", "v", "w0"};

        for (int id = 0; id < 7; id++) {
            if ((cfg->savedetflag >> id) & 0x1) {
                addcolumns(dat, dname[id], colnum[id], isuint[id], false, (cfg->extrasrclen > 1) && id == 0);
            }
        }
    }

    if (cfg->issaveseed && seeds != NULL) {
        dat["seed"] = mcx_ndarray(seeds, jdai::DType::UInt8, {count, (uint64_t)cfg->his.seedbyte}, false);
        rawbytes += (size_t)count * cfg->his.seedbyte;
    }

    obj[istraj ? "Trajectory" : "PhotonData"] = dat;
    root["MCXData"] = obj;

    const char* tag = istraj ? "traj" : "detp";
    const char* ext = isbjd ? "jdb" : "jdt";

    if (cfg->rootpath[0]) {
#ifdef WIN32
        snprintf(fhistory, MAX_FULL_PATH, "%s\\%s_%s.%s", cfg->rootpath, cfg->session, tag, ext);
#else
        snprintf(fhistory, MAX_FULL_PATH, "%s/%s_%s.%s", cfg->rootpath, cfg->session, tag, ext);
#endif
    } else {
        snprintf(fhistory, MAX_FULL_PATH, "%s_%s.%s", cfg->session, tag, ext);
    }

    mcx_jsave(root, fhistory, mcx_saveopt(cfg, isbjd != 0, false), doappend != 0, rawbytes, cfg);
}

} // namespace

void mcx_savejnii(void* vol, int ndim, uint* dims, float* voxelsize, char* name, int isfloat, int iscol, int elemsize, mcconfig* cfg) {
    mmc_savejnifti(vol, ndim, dims, voxelsize, name, isfloat, iscol, elemsize, 0, cfg);
}

void mcx_savebnii(void* vol, int ndim, uint* dims, float* voxelsize, char* name, int isfloat, int iscol, int elemsize, mcconfig* cfg) {
    mmc_savejnifti(vol, ndim, dims, voxelsize, name, isfloat, iscol, elemsize, 1, cfg);
}

void mcx_savejdet(float* ppath, void* seeds, uint count, int doappend, mcconfig* cfg) {
    mmc_savedetfile(ppath, seeds, count, doappend, 0, cfg);
}

void mcx_savejdb(float* ppath, void* seeds, uint count, int doappend, mcconfig* cfg) {
    mmc_savedetfile(ppath, seeds, count, doappend, 1, cfg);
}

/**
 * @brief Save the simulation settings, with the mesh, as a JSON input file (--dumpjson)
 *
 * @param[in] filename: the output file, "-" for the log
 * @param[in] cfg: simulation configuration
 */

void mcx_savejdata(char* filename, mcconfig* cfg) {
    jdata root = jdata::object();
    std::vector<float> fkeep;
    int i;

    {
        jdata obj = jdata::object();
        obj["ID"] = cfg->session;
        obj["Photons"] = (uint64_t)cfg->nphoton;
        obj["RNGSeed"] = (uint32_t)cfg->seed;
        obj["DoMismatch"] = (cfg->isreflect > 1) ? jdata((int)cfg->isreflect) : jdata(cfg->isreflect != 0);
        obj["DoSaveVolume"] = (cfg->issave2pt != 0);
        obj["DoNormalize"] = (cfg->isreflect > 1) ? jdata((int)cfg->isnormalized) : jdata(cfg->isnormalized != 0);
        obj["DoPartialPath"] = (cfg->issavedet != 0);
        obj["DoSaveRef"] = cfg->issaveref ? jdata((int)cfg->issaveref) : jdata(false);
        obj["DoSaveExit"] = (cfg->issaveexit != 0);
        obj["DoSaveSeed"] = (cfg->issaveseed != 0);
        obj["DoAutoThread"] = (cfg->autopilot > 1) ? jdata((int)cfg->autopilot) : jdata(cfg->autopilot != 0);
        obj["DoDCS"] = (cfg->ismomentum != 0);
        obj["DoSpecular"] = (cfg->isspecular != 0);

        if (cfg->rootpath[0] != '\0') {
            obj["RootPath"] = cfg->rootpath;
        }

        obj["DebugFlag"] = (int)cfg->debuglevel;
        obj["BasisOrder"] = (int)cfg->basisorder;
        {
            char cflag[2] = {raytracing[(int)cfg->method], '\0'};
            obj["RayTracer"] = cflag;
        }

        if (cfg->outputformat >= 0) {
            obj["OutputFormat"] = outputformat[(int)cfg->outputformat];
        }

        if (cfg->outputtype >= 0) {
            char outputtypestr[2] = {outputtype[(int)cfg->outputtype], '\0'};
            obj["OutputType"] = outputtypestr;
        }

        root["Session"] = obj;
    }

    {
        jdata obj = jdata::object();
        obj["T0"] = cfg->tstart;
        obj["T1"] = cfg->tend;
        obj["Dt"] = cfg->tstep;

        if (cfg->omega > 0.f) { /* modulation angular frequency (rad/s) of RF simulations */
            obj["Omega"] = cfg->omega;
        }

        if (cfg->nout > 1.f) {
            obj["N0"] = cfg->nout;
        }

        root["Forward"] = obj;
    }

    {
        jdata obj = jdata::object(), media = jdata::array();
        obj["LengthUnit"] = cfg->unitinmm;

        for (i = 0; i < cfg->medianum; i++) {
            jdata m = jdata::object();
            m["mua"] = cfg->prop[i].mua / cfg->unitinmm;
            m["mus"] = cfg->prop[i].mus / cfg->unitinmm;
            m["g"] = cfg->prop[i].g;
            m["n"] = cfg->prop[i].n;
            media.push_back(m);
        }

        obj["Media"] = media;
        obj["Dim"] = mcx_intlist(&(cfg->dim.x), 3);
        root["Domain"] = obj;
    }

    {
        jdata obj = jdata::object(), sub = jdata::object();

        if (cfg->srctype >= 0) {
            sub["Type"] = srctypeid[(int)cfg->srctype];
        }

        if (cfg->extrasrclen > 1 && cfg->srcdata) {
            /* multiple sources are written as Nsrc x 4 Pos/Dir/Param1/Param2 arrays, with the source
               weight in Pos(:,4); srcdata[0] mirrors the main source (extrasrclen counts all sources).
               The detectors appended as adjoint sources are added later by mmc_prep, not saved here */
            const char* fieldname[4] = {"Pos", "Dir", "Param1", "Param2"};
            const float* first[4] = {&(cfg->srcpos.x), &(cfg->srcdir.x), &(cfg->srcparam1.x), &(cfg->srcparam2.x)};

            for (int j = 0; j < 4; j++) {
                jdata rows = jdata::array();
                rows.push_back(mcx_floatlist(first[j], 4));

                for (i = 1; i < cfg->extrasrclen; i++) {
                    const float4* f[4] = {&cfg->srcdata[i].srcpos, &cfg->srcdata[i].srcdir, &cfg->srcdata[i].srcparam1, &cfg->srcdata[i].srcparam2};
                    rows.push_back(mcx_floatlist(&f[j]->x, 4));
                }

                sub[fieldname[j]] = rows;
            }
        } else {
            sub["Pos"] = mcx_floatlist(&(cfg->srcpos.x), 3);
            sub["Dir"] = mcx_floatlist(&(cfg->srcdir.x), 4);
            sub["Param1"] = mcx_floatlist(&(cfg->srcparam1.x), 4);
            sub["Param2"] = mcx_floatlist(&(cfg->srcparam2.x), 4);
        }

        sub["SrcNum"] = (int)cfg->srcnum;

        if (cfg->srcpattern) {
            /* the pattern of pattern sources, Nsrc x Nx x Ny (Nx, Ny in srcparam1.w, srcparam2.w),
               written row-major; the reader converts it back with mcx_convertrow2col */
            uint dims[4] = {(uint)cfg->srcnum, (uint)cfg->srcparam1.w, (uint)cfg->srcparam2.w, 1};
            uint* pdims = dims + (cfg->srcnum == 1);
            int ndim = 2 + (cfg->srcnum > 1);
            fkeep.resize((size_t)pdims[0] * pdims[1] * pdims[2]);

            for (uint x = 0; x < pdims[0]; x++)
                for (uint y = 0; y < pdims[1]; y++)
                    for (uint z = 0; z < pdims[2]; z++) {
                        fkeep[((size_t)x * pdims[1] + y) * pdims[2] + z] = cfg->srcpattern[((size_t)z * pdims[1] + y) * pdims[0] + x];
                    }

            sub["Pattern"] = mcx_ndarray(fkeep.data(), jdai::DType::Single, std::vector<uint64_t>(pdims, pdims + ndim), false);
        }

        if (cfg->srcid) {
            sub["ID"] = cfg->srcid;
        }

        obj["Source"] = sub;

        jdata dets = jdata::array();

        for (i = 0; i < cfg->detnum; i++) {
            jdata d = jdata::object();
            d["Pos"] = mcx_floatlist(&(cfg->detpos[i].x), 3);
            d["R"] = cfg->detpos[i].w;

            if (cfg->detdir) {
                d["Dir"] = mcx_floatlist(&(cfg->detdir[i].x), 4);
            }

            dets.push_back(d);
        }

        obj["Detector"] = dets;

        if (cfg->sdmap && cfg->sdmaplen) {
            jdata map = jdata::array();

            for (i = 0; i < (int)cfg->sdmaplen; i++) {
                int pair[2] = {(int)cfg->sdmap[i << 1] + 1, (int)cfg->sdmap[(i << 1) + 1] + 1};
                map.push_back(mcx_intlist(pair, 2));
            }

            obj["SDMap"] = map;
        }

        root["Optode"] = obj;
    }

    /* the "Shapes" constructs: InitElem, MeshNode, MeshElem, MeshSurf and MeshROI */
    {
        jdata obj = jdata::object();

        if (cfg->meshtag[0] && cfg->nodenum == 0) {
            obj["MeshID"] = cfg->meshtag;
        } else if (cfg->nodenum && (cfg->elemnum || cfg->surfnum)) {
            obj["MeshNode"] = mcx_ndarray(cfg->node, jdai::DType::Single, {(uint64_t)cfg->nodenum, 3}, false);

            if (cfg->elemnum) {
                obj["MeshElem"] = mcx_ndarray(cfg->elem, jdai::DType::Int32, {(uint64_t)cfg->elemnum, (uint64_t)cfg->elemlen + 1}, false);
            }

            if (cfg->surfnum) {
                obj["MeshSurf"] = mcx_ndarray(cfg->surf, jdai::DType::Int32, {(uint64_t)cfg->surfnum, 5}, false);
            }

            if (cfg->roidata) {
                uint64_t rows = (cfg->roitype == rtNode ? cfg->nodenum : cfg->elemnum);
                uint64_t cols = (cfg->roitype == rtNode ? 1 : (cfg->roitype == rtEdge ? 6 : 4));
                obj["MeshROI"] = mcx_ndarray(cfg->roidata, jdai::DType::Single, {rows, cols}, false);
            }
        } else {
            MMC_ERROR(-10, "incomplete mesh data");
        }

        obj["InitElem"] = cfg->e0;
        root["Shapes"] = obj;
    }

    neurojson::SaveOptions o = mcx_saveopt(cfg, false, false);

    if (o.jdata.compression.empty()) {
        o.jdata.compression = "base64";
    }

    mcx_jsave(root, filename, o, false, 0, cfg);
}

/*==============================================================================
  JData arrays from C (used by the unit tests)
==============================================================================*/

char* mcx_jdata_encode(void* vol, int ndim, uint* dims, const char* type, int zipid, int iscol, int isbjd, size_t* len, mcconfig* cfg) {
    jdata root = jdata::object();
    int oldzip = cfg->zipid;

    cfg->zipid = zipid;
    neurojson::SaveOptions o = mcx_saveopt(cfg, isbjd != 0, false);
    cfg->zipid = oldzip;
    o.json.indent = "";
    o.json.final_newline = false;

    try {
        root["a"] = mcx_ndarray(vol, mcx_dtype(type), std::vector<uint64_t>(dims, dims + ndim), iscol != 0);
        std::string bytes = jdai::save_bytes(root, o);
        char* out = (char*)malloc(bytes.size() + 1);
        memcpy(out, bytes.data(), bytes.size());
        out[bytes.size()] = '\0';

        if (len) {
            *len = bytes.size();
        }

        return out;
    } catch (const std::exception&) {
        return NULL;
    }
}

int mcx_jdata_decode(const char* data, size_t len, void** vol, int* ndim, uint* dims, int maxdim, char* type, mcconfig* cfg) {
    jdai::LoadOptions opt;
    jdata root;
    std::string t;

    opt.decode = false;

    try {
        root = jdai::load_bytes((const uint8_t*)data, len ? len : strlen(data), opt);
    } catch (const std::exception&) {
        MMC_ERROR(-1, "invalid JData array");
    }

    const jdata* node = (root.is_object() && root.size() == 1 && root.contains("a")) ? &root["a"] : &root;
    int ret = mcx_jdecode(node, vol, ndim, dims, maxdim, t, cfg, 1);

    if (type) {
        snprintf(type, 16, "%s", t.c_str());
    }

    return ret;
}

#endif /* MCX_CONTAINER */
