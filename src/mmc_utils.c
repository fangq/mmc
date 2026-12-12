/***************************************************************************//**
**  \mainpage Mesh-based Monte Carlo (MMC) - a 3D photon simulator
**
**  \author Qianqian Fang <q.fang at neu.edu>
**  \copyright Qianqian Fang, 2010-2026
**
**  \section sref Reference:
**  \li \c (\b Fang2010) Qianqian Fang, <a href="http://www.opticsinfobase.org/abstract.cfm?uri=boe-1-1-165">
**          "Mesh-based Monte Carlo Method Using Fast Ray-Tracing
**          in Plucker Coordinates,"</a> Biomed. Opt. Express, 1(1) 165-175 (2010).
**  \li \c (\b Fang2012) Qianqian Fang and David R. Kaeli,
**           <a href="https://www.osapublishing.org/boe/abstract.cfm?uri=boe-3-12-3223">
**          "Accelerating mesh-based Monte Carlo method on modern CPU architectures,"</a>
**          Biomed. Opt. Express 3(12), 3223-3230 (2012)
**  \li \c (\b Yao2016) Ruoyang Yao, Xavier Intes, and Qianqian Fang,
**          <a href="https://www.osapublishing.org/boe/abstract.cfm?uri=boe-7-1-171">
**          "Generalized mesh-based Monte Carlo for wide-field illumination and detection
**           via mesh retessellation,"</a> Biomed. Optics Express, 7(1), 171-184 (2016)
**  \li \c (\b Fang2019) Qianqian Fang and Shijie Yan,
**          <a href="http://dx.doi.org/10.1117/1.JBO.24.11.115002">
**          "Graphics processing unit-accelerated mesh-based Monte Carlo photon transport
**           simulations,"</a> J. of Biomedical Optics, 24(11), 115002 (2019)
**  \li \c (\b Yuan2021) Yaoshen Yuan, Shijie Yan, and Qianqian Fang,
**          <a href="https://www.osapublishing.org/boe/fulltext.cfm?uri=boe-12-1-147">
**          "Light transport modeling in highly complex tissues using the implicit
**           mesh-based Monte Carlo algorithm,"</a> Biomed. Optics Express, 12(1) 147-161 (2021)
**
**  \section slicense License
**          GPL v3, see LICENSE.txt for details
*******************************************************************************/

/***************************************************************************//**
\file    mmc_utils.c

\brief   MC simulation settings and command line option processing unit
*******************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <time.h>
#ifdef _POSIX_SOURCE
    #include <sys/ioctl.h>
#endif
#include "mmc_utils.h"
#include "mmc_const.h"
#include "mmc_bench.h"
#include "mmc_neurojson.h"

#if defined(_WIN32) && defined(USE_OS_TIMER) && !defined(MCX_CONTAINER)
    #include "mmc_tictoc.h"
#endif

#ifdef MCX_EMBED_CL
    #include "mmc_core.clh"
#endif
#include "nifti1.h"

/* the number of floats the input file gave for the source pattern, checked in
   mcx_validatecfg against what the pattern dimensions and SrcNum will read */
size_t srcpatternlen = 0;   /* also set by the JSON reader, mmc_jdata.cpp */

/**
 * Macro to include unit name and line number in the error message
 */
#define MMC_ASSERT(id)   mcx_assert(id,__FILE__,__LINE__)


#define MIN_HEADER_SIZE 348    /**< Analyze header size */
#define NII_HEADER_SIZE 352    /**< NIFTI header size */
#define GL_RGBA32F 0x8814

/**
 * Short command line options
 * If a short command line option is '-' that means it only has long/verbose option.
 * Array terminates with '\0'.
 */

const char shortopt[] = {'h', 'E', 'f', 'n', 'A', 't', 'T', 's', 'a', 'g', 'b', 'D', 'G',
                         'd', 'r', 'S', 'e', 'U', 'R', 'l', 'L', 'I', '-', 'u', 'C', 'M',
                         'i', 'V', 'O', '-', 'F', 'q', 'x', 'P', 'k', 'v', 'm', '-', '-',
                         'J', 'o', 'H', '-', 'W', 'X', '-', 'c', 'Q', '-', 'Z', 'N', 'j',
                         '-', '-', '-', '-', '\0'
                        };

/**
 * Long command line options
 * The length of this array must match the length of shortopt[], terminates with ""
 */

const char* fullopt[] = {"--help", "--seed", "--input", "--photon", "--autopilot",
                         "--thread", "--blocksize", "--session", "--array",
                         "--gategroup", "--reflect", "--debug", "--gpu", "--savedet",
                         "--repeat", "--save2pt", "--minenergy",
                         "--normalize", "--skipradius", "--log", "--listgpu",
                         "--printgpu", "--root", "--unitinmm", "--basisorder",
                         "--method", "--interactive", "--specular", "--outputtype",
                         "--momentum", "--outputformat", "--saveseed", "--saveexit",
                         "--replaydet", "--voidtime", "--version", "--mc", "--atomic",
                         "--debugphoton", "--compileropt", "--optlevel", "--maxdetphoton",
                         "--buffer", "--workload", "--saveref", "--gridsize", "--compute",
                         "--bench", "--dumpjson", "--zip", "--net", "--json", "--maxjumpdebug",
                         "--srcid", "--kernel", "--jdata", ""
                        };

extern char pathsep;

/**
 * Debug flags
 * R: debug random number generator
 * M: record photon movement and trajectory
 * P: show progress bar
 */

const char debugflag[] = {'S', 'C', 'B', 'W', 'D', 'I', 'O', 'X', 'A', 'T', 'R', 'P', 'E', 'M', '\0'};

/**
 * Selecting mesh-based ray-tracing algorithm:
 * p: Plucker-based ray-tracer, see Fang2010
 * h: Havel-based SSE4 ray-tracer, see Fang2012
 * b: Badouel ray-tracing algorithm, see Fang2011
 * s: branch-less Badouel SSE4 ray-tracer, see Fang2011
 * g: grid-output using dual-mesh MMC
 */

const char raytracing[] = {'p', 'h', 'b', 's', 'g', '\0'};

/**
 * Output data types
 * x: fluence rate
 * f: fluence
 * e: energy deposition
 * j: jacobian for mua
 * p: scattering counts for computing Jacobians for mus
 */

const char outputtype[] = {'x', 'f', 'e', 'j', 'l', 'p', 'r', 's', 'a', 'd', 'u', 'v', 'w', 'q', '\0'};

/**
 * Output file format
 * mc2: binary mc2 format to store fluence volume data
 * nii: output fluence in nii format
 * hdr: output volume in Analyze hdr/img format
 * ubj: output volume in unversal binary json format (not implemented)
 */

const char* outputformat[] = {"ascii", "bin", "nii", "hdr", "mc2", "tx3", "jnii", "bnii", ""};

/**
 * Source type specifier
 * User can specify the source type using a string
 */

const char* srctypeid[] = {"pencil", "isotropic", "cone", "gaussian", "planar",
                           "pattern", "fourier", "arcsine", "disk", "fourierx", "fourierx2d", "zgaussian", "line", "slit",
                           "pencilarray", "pattern3d", "hyperboloid", "ring", ""
                          };

/**
 * Flag to decide if parameter has been initialized over command line
 */

char flagset[256] = {'\0'};


/**
 * Flag for JData compression methods
 */

const char* zipformat[] = {"zlib", "gzip", "base64", "lzip", "lzma", "lz4", "lz4hc", ""};

/**
 * Flag to decide which platform to run mmc
 */

const char* computebackend[] = {"sse", "opencl", "cuda", "optix", ""};

/**
 * @brief Initializing the simulation configuration with default values
 *
 * Constructor of the simulation configuration, initializing all field to default values
 */

void mcx_initcfg(mcconfig* cfg) {
    cfg->medianum = 0;
    cfg->srcnum = 1;
    cfg->detnum = 0;
    cfg->e0 = 0;
    cfg->dim.x = 0;
    cfg->dim.y = 0;
    cfg->dim.z = 0;
    cfg->steps.x = 1.f;
    cfg->steps.y = 1.f;
    cfg->steps.z = 1.f;
    cfg->nblocksize = 64;
    cfg->nphoton = 0;
    cfg->nthread = 1024 * 8;
    cfg->seed = 0x623F9A9E;
    cfg->isrowmajor = 0;    /* not needed */
    cfg->maxgate = 1;
    cfg->implicit = 0;
    cfg->isreflect = 1;
    cfg->isref3 = 1;
    cfg->isnormalized = 1;
    cfg->issavedet = 0;
    cfg->respin = 1;
    cfg->issave2pt = 1;
    cfg->isgpuinfo = 0;
    cfg->basisorder = 1;
    cfg->compute = cbOpenCL;

    cfg->isdumpjson = 0;
    cfg->zipid = zmZlib;
    cfg->ziplevel = 0;
    cfg->zipthread = 0;
    cfg->zipshuffle = 0;
    cfg->zipmin = 0;
    cfg->bjalign = 0;
    cfg->zipchunkndim = 0;
    cfg->zipindex = 0;
    cfg->zipconst = 0;
    memset(cfg->jsonfile, 0, MAX_PATH_LENGTH);
    cfg->shapedata = NULL;
    cfg->extrajson = NULL;

#if defined(USE_OPENCL) || defined(USE_CUDA) || defined(USE_OPTIX)
    cfg->method = rtBLBadouelGrid;
#else
#ifndef MMC_USE_SSE
    cfg->method = rtPlucker;
#else
    cfg->method = rtHavel;
#endif
#endif
    cfg->prop = NULL;
    cfg->detpos = NULL;
    cfg->vol = NULL;
    cfg->session[0] = '\0';
    cfg->meshtag[0] = '\0';
    cfg->minenergy = 1e-6f;
    cfg->flog = stdout;
    cfg->printnum = 0;
    cfg->sradius = 0.f;
    cfg->rootpath[0] = '\0';
    cfg->seedfile[0] = '\0';
    cfg->debuglevel = 0;
    cfg->minstep = 1.f;
    cfg->roulettesize = 10.f;
    cfg->nout = 1.f;
    cfg->unitinmm = 1.f;
    cfg->srctype = 0;
    cfg->isspecular = 0;
    cfg->issaveref = 0;
    cfg->outputtype = otFlux;
    cfg->outputformat = ofASCII;
    cfg->omega = 0.f;
    cfg->extrasrclen = 0;
    cfg->srcdata = NULL;
    cfg->srcid = 0;
    cfg->adjointmode = 0;
    cfg->nodemua = NULL;
    cfg->nodemusp = NULL;
    cfg->isnodalmua = 0;
    cfg->isnodalmusp = 0;
    cfg->detdir = NULL;
    cfg->sdmap = NULL;
    cfg->sdmaplen = 0;
    cfg->exportadjoint = NULL;
    cfg->exportjacob = NULL;
    cfg->ismomentum = 0;
    cfg->issaveseed = 0;
    cfg->issaveexit = 0;
    cfg->photonseed = NULL;
    cfg->replaydet = 0;
    cfg->replayweight = NULL;
    cfg->replaytime = NULL;
    cfg->isextdet = 0;
    cfg->srcdir.w = 0.f;
    cfg->debugphoton = -1;
    cfg->savedetflag = 0x47;
    cfg->mediabyte = 1;

    cfg->tstart = 0.f;
    cfg->tstep = 0.f;
    cfg->tend = 0.f;

    cfg->mcmethod = mmMCX;

    memset(&(cfg->his), 0, sizeof(history));
    cfg->his.version = 1;
    cfg->his.unitinmm = 1.f;
    cfg->his.normalizer = 1.f;
    cfg->his.respin = 1;
    cfg->his.srcnum = cfg->srcnum;
    cfg->his.savedetflag = 0;

    memcpy(cfg->his.magic, "MCXH", 4);

    memset(&(cfg->srcpos), 0, sizeof(float3));
    memset(&(cfg->srcdir), 0, sizeof(float3));
    memset(&(cfg->bary0), 0, sizeof(float4));
    memset(&(cfg->srcparam1), 0, sizeof(float4));
    memset(&(cfg->srcparam2), 0, sizeof(float4));
    cfg->srcpattern = NULL;
    srcpatternlen = 0;
    cfg->voidtime = 1;
    memset(cfg->checkpt, 0, sizeof(unsigned int)*MAX_CHECKPOINT);

    memset(&(cfg->detparam1), 0, sizeof(float4));
    memset(&(cfg->detparam2), 0, sizeof(float4));
    cfg->detpattern = NULL;

    cfg->optlevel = 3;

    memset(cfg->deviceid, 0, MAX_DEVICE);
    memset(cfg->workload, 0, MAX_DEVICE * sizeof(float));
    cfg->deviceid[0] = '1'; /*use the first GPU device by default*/
    memset(cfg->compileropt, 0, MAX_PATH_LENGTH);
    memset(cfg->kernelfile, 0, MAX_PATH_LENGTH);
    cfg->maxdetphoton = 1000000;
    cfg->exportfield = NULL;
    cfg->exportdetected = NULL;
    cfg->exportseed = NULL;
    cfg->detectedcount = 0;
    cfg->energytot = NULL;
    cfg->energyesc = NULL;
    cfg->runtime = 0;
    cfg->autopilot = 1;
    cfg->gpuid = 0;
    cfg->maxjumpdebug = 10000000;
    cfg->exportdebugdata = NULL;
    cfg->debugdatalen = 0;
    cfg->nodenum = 0;
    cfg->elemnum = 0;
    cfg->elemlen = 0;
    cfg->node = NULL;
    cfg->elem = NULL;
    cfg->surf = NULL;
    cfg->surfnum = 0;
    cfg->roitype = rtNone;
    cfg->roidata = NULL;
    cfg->roidatalen = 0;
    cfg->roiprim = NULL;
    cfg->nroiprim = 0;

#ifdef MCX_EMBED_CL
    cfg->clsource = (char*)mmc_core_cl;
#else
    cfg->clsource = NULL;
#endif
#ifdef MCX_CONTAINER
    cfg->parentid = mpMATLAB;
#else
    cfg->parentid = mpStandalone;
#endif
}

/**
 * @brief Clearing the simulation configuration data structure
 *
 * Destructor of the simulation configuration, delete all dynamically allocated members
 */

void mcx_clearcfg(mcconfig* cfg) {
    if (cfg->medianum) {
        free(cfg->prop);
    }

    if (cfg->detnum) {
        free(cfg->detpos);
    }

    if (cfg->vol) {
        free(cfg->vol);
    }

    if (cfg->srcpattern) {
        free(cfg->srcpattern);
    }

    if (cfg->detpattern) {
        free(cfg->detpattern);
    }

    if (cfg->photonseed) {
        free(cfg->photonseed);
    }

    if (cfg->replayweight) {
        free(cfg->replayweight);
    }

    if (cfg->replaytime) {
        free(cfg->replaytime);
    }

    if (cfg->exportseed) {
        free(cfg->exportseed);
    }

    if (cfg->exportdetected) {
        free(cfg->exportdetected);
    }

    if (cfg->exportdebugdata) {
        free(cfg->exportdebugdata);
    }

    if (cfg->exportadjoint) {
        free(cfg->exportadjoint);
        cfg->exportadjoint = NULL;
    }

    if (cfg->exportjacob) {
        free(cfg->exportjacob);
        cfg->exportjacob = NULL;
    }

    if (cfg->srcdata) {
        free(cfg->srcdata);
        cfg->srcdata = NULL;
    }

    if (cfg->detdir) {
        free(cfg->detdir);
        cfg->detdir = NULL;
    }

    if (cfg->sdmap) {
        free(cfg->sdmap);
        cfg->sdmap = NULL;
        cfg->sdmaplen = 0;
    }

    if (cfg->nodemua) {
        free(cfg->nodemua);
        cfg->nodemua = NULL;
    }

    if (cfg->nodemusp) {
        free(cfg->nodemusp);
        cfg->nodemusp = NULL;
    }

    if (cfg->flog && cfg->flog != stdout && cfg->flog != stderr) {
        fclose(cfg->flog);
    }

    if (cfg->shapedata) {
        free(cfg->shapedata);
    }

    if (cfg->extrajson) {
        free(cfg->extrajson);
    }

    if (cfg->node) {
        free(cfg->node);
    }

    if (cfg->elem) {
        free(cfg->elem);
    }

    if (cfg->surf) {
        free(cfg->surf);
    }

    free(cfg->roiprim);
    cfg->roiprim = NULL;

    if (cfg->roidata) {
        free(cfg->roidata);
    }

    if (cfg->energytot) {
        free(cfg->energytot);
    }

    if (cfg->energyesc) {
        free(cfg->energyesc);
    }

#ifndef MCX_EMBED_CL

    if (cfg->clsource && cfg->clsource != (char*)mmc_core_cl) {
        free(cfg->clsource);
    }

#endif
    mcx_initcfg(cfg);
}

/**
 * @brief Reset and clear the GPU information data structure
 *
 * Clearing the GPU information data structure
 */

void mcx_cleargpuinfo(GPUInfo** gpuinfo) {
    if (*gpuinfo) {
        free(*gpuinfo);
        *gpuinfo = NULL;
    }
}


#ifndef MCX_CONTAINER

/**
 * @brief Save volumetric output (fluence etc) to an Nifty format binary file
 *
 * @param[in] dat: volumetric data to be saved
 * @param[in] len: total byte length of the data to be saved
 * @param[in] name: output file name (will append '.nii')
 * @param[in] type32bit: type of the data, only support 32bit per record
 * @param[in] outputformatid: decide if save as nii or analyze format
 * @param[in] cfg: simulation configuration
 */

void mcx_savenii(OutputType* dat, size_t len, char* name, int type32bit, int outputformatid, mcconfig* cfg) {
    FILE* fp;
    char fname[MAX_PATH_LENGTH] = {'\0'};
    nifti_1_header hdr;
    nifti1_extender pad = {{0, 0, 0, 0}};
    OutputType* logval = dat;
    size_t i;

    memset((void*)&hdr, 0, sizeof(hdr));
    hdr.sizeof_hdr = MIN_HEADER_SIZE;
    hdr.dim[0] = 4;
    hdr.dim[1] = cfg->dim.x;
    hdr.dim[2] = cfg->dim.y;
    hdr.dim[3] = cfg->dim.z;
    hdr.dim[4] = len / (cfg->dim.x * cfg->dim.y * cfg->dim.z);
    hdr.datatype = type32bit;
    hdr.bitpix = (type32bit == NIFTI_TYPE_FLOAT64) ? 64 : 32;
    hdr.pixdim[1] = cfg->steps.x;
    hdr.pixdim[2] = cfg->steps.y;
    hdr.pixdim[3] = cfg->steps.z;
    hdr.intent_code = NIFTI_INTENT_NONE;

    if (type32bit == NIFTI_TYPE_FLOAT32 || type32bit == NIFTI_TYPE_FLOAT64) {
        hdr.pixdim[4] = cfg->tstep * 1e6f;
    } else {
        short* mask = (short*)logval;

        for (i = 0; i < len; i++) {
            mask[(i << 1)]    = (((unsigned int*)dat)[i] & MED_MASK);
            mask[(i << 1) + 1] = (((unsigned int*)dat)[i] & DET_MASK) >> 31;
        }

        hdr.datatype = NIFTI_TYPE_UINT16;
        hdr.bitpix = 16;
        hdr.dim[1] = 2;
        hdr.dim[2] = cfg->dim.x;
        hdr.dim[3] = cfg->dim.y;
        hdr.dim[4] = cfg->dim.z;
        hdr.pixdim[4] = cfg->unitinmm;
        hdr.pixdim[1] = 1.f;
    }

    if (outputformatid == ofNifti) {
        strncpy(hdr.magic, "n+1\0", 4);
        hdr.vox_offset = (float) NII_HEADER_SIZE;
    } else {
        strncpy(hdr.magic, "ni1\0", 4);
        hdr.vox_offset = (float)0;
    }

    hdr.scl_slope = 0.f;
    hdr.xyzt_units = NIFTI_UNITS_MM | NIFTI_UNITS_USEC;

    sprintf(fname, "%s.%s", name, outputformat[outputformatid]);

    if (( fp = fopen(fname, "wb")) == NULL) {
        mcx_error(-9, "Error opening header file for write", __FILE__, __LINE__);
    }

    if (fwrite(&hdr, MIN_HEADER_SIZE, 1, fp) != 1) {
        mcx_error(-9, "Error writing header file", __FILE__, __LINE__);
    }

    if (outputformatid == ofNifti) {
        if (fwrite(&pad, 4, 1, fp) != 1) {
            mcx_error(-9, "Error writing header file extension pad", __FILE__, __LINE__);
        }

        if (fwrite(logval, (size_t)(hdr.bitpix >> 3), hdr.dim[1]*hdr.dim[2]*hdr.dim[3]*hdr.dim[4], fp) !=
                hdr.dim[1]*hdr.dim[2]*hdr.dim[3]*hdr.dim[4]) {
            mcx_error(-9, "Error writing data to file", __FILE__, __LINE__);
        }

        fclose(fp);
    } else if (outputformatid == ofAnalyze) {
        fclose(fp);  /* close .hdr file */

        sprintf(fname, "%s.img", name);

        fp = fopen(fname, "wb");

        if (fp == NULL) {
            mcx_error(-9, "Error opening img file for write", __FILE__, __LINE__);
        }

        if (fwrite(logval, (size_t)(hdr.bitpix >> 3), hdr.dim[1]*hdr.dim[2]*hdr.dim[3]*hdr.dim[4], fp) !=
                hdr.dim[1]*hdr.dim[2]*hdr.dim[3]*hdr.dim[4]) {
            mcx_error(-9, "Error writing img file", __FILE__, __LINE__);
        }

        fclose(fp);
    } else {
        mcx_error(-9, "Output format is not supported", __FILE__, __LINE__);
    }
}





void mcx_savefloatjnii(float* vol, int ndim, uint* dims, float* voxelsize, char* name, mcconfig* cfg) {
    mcx_savejnii(vol, ndim, dims, voxelsize, name, 1, 1, sizeof(float), cfg);
}

void mcx_savefloatbnii(float* vol, int ndim, uint* dims, float* voxelsize, char* name, mcconfig* cfg) {
    mcx_savebnii(vol, ndim, dims, voxelsize, name, 1, 1, sizeof(float), cfg);
}

/**
 * @brief Save volumetric output (fluence etc) to mc2 format binary file
 *
 * @param[in] dat: volumetric data to be saved
 * @param[in] len: total byte length of the data to be saved
 * @param[in] cfg: simulation configuration
 */

void mcx_savedata(OutputType* dat, size_t len, mcconfig* cfg, int isref) {
    FILE* fp;
    char name[MAX_FULL_PATH];
    char fname[MAX_FULL_PATH + 20];
    unsigned int glformat = GL_RGBA32F;

    if (cfg->rootpath[0])
#ifdef WIN32
        sprintf(name, "%s\\%s", cfg->rootpath, cfg->session);

#else
        sprintf(name, "%s/%s", cfg->rootpath, cfg->session);
#endif

    else {
        sprintf(name, "%s", cfg->session);
    }

    if (!isref && (cfg->outputformat == ofNifti || cfg->outputformat == ofAnalyze)) {
        mcx_savenii(dat, len, name, NIFTI_TYPE_FLOAT64, cfg->outputformat, cfg);
        return;
    } else if (cfg->outputformat == ofJNifti || cfg->outputformat == ofBJNifti) {
        uint dims[6] = {cfg->dim.x, cfg->dim.y, cfg->dim.z, cfg->maxgate, cfg->srcnum, 1}, lastdim = 5;
        float voxelsize[6] = {cfg->steps.x, cfg->steps.y, cfg->steps.z, cfg->tstep, 1, 1};

        if (cfg->method != rtBLBadouelGrid) { /* mesh_saveweight() passes {slots, gates, nodes/elements/faces} in cfg->dim */
            dims[0] = cfg->dim.z;
            dims[1] = cfg->dim.y;
            dims[2] = cfg->dim.x;
            dims[3] = 1;
            lastdim = 3;
            voxelsize[0] = 1.f;
            voxelsize[1] = cfg->tstep;
            voxelsize[2] = 1.f;
            voxelsize[3] = 1.f;
        }

        if (cfg->seed == SEED_FROM_FILE && (cfg->replaydet == -1 && cfg->detnum > 1)) {
            dims[lastdim] *= cfg->detnum;
        }

        if (cfg->outputformat == ofJNifti) {
            mcx_savejnii(dat, lastdim + (dims[lastdim] > 1), dims, voxelsize, name, 1, (cfg->method == rtBLBadouelGrid), sizeof(OutputType), cfg);
        } else {
            mcx_savebnii(dat, lastdim + (dims[lastdim] > 1), dims, voxelsize, name, 1, (cfg->method == rtBLBadouelGrid), sizeof(OutputType), cfg);
        }

        return;
    }

    sprintf(fname, "%s%s.%s", name, (isref ? "_dref" : ""), (isref ? "bin" : outputformat[(int)cfg->outputformat]));
    fp = fopen(fname, "wb");

    if (fp == NULL) {
        mcx_error(-2, "can not save data to disk", __FILE__, __LINE__);
    }

    if (!isref && cfg->outputformat == ofTX3) {
        fwrite(&glformat, sizeof(unsigned int), 1, fp);
        fwrite(&(cfg->dim.x), sizeof(int), 3, fp);
    }

    fwrite(dat, sizeof(OutputType), len, fp);
    fclose(fp);
}



#endif

/**
 * @brief Print a message to the console or a log file
 *
 * @param[in] cfg: simulation configuration
 * @param[in] str: a string to be printed
 */

void mcx_printlog(mcconfig* cfg, char* str) {
    if (cfg->flog > 0) { /*stdout is 1*/
        MMC_FPRINTF(cfg->flog, "%s\n", str);
    }
}

/**
 * @brief Normalize the solution by multiplying a scaling factor
 *
 * @param[in,out] field: volumetric data before normalization
 * @param[in] scale: the scaling factor (or normalization factor) to be applied
 * @param[in] fieldlen: the length (floating point) of elements in the volume
 */

void mcx_normalize(float field[], float scale, int fieldlen) {
    int i;

    for (i = 0; i < fieldlen; i++) {
        field[i] *= scale;
    }
}

/** set by the MATLAB/Python modules: runs a photon of mmc_run_mp in a try block, see mmc_utils.h */
int (*mmc_task_guard)(void (*task)(void*), void* arg) = NULL;

static volatile int mmc_deferred_id = 0;  /**< the id of the first error raised in a parallel region, 0: none */
static char mmc_deferred_msg[MAX_FULL_PATH], mmc_deferred_file[MAX_FULL_PATH];
static int mmc_deferred_line = 0;

/**
 * @brief Record an error raised in an OpenMP parallel region, to raise it again after the region
 *
 * Only the first error is kept; outside of a parallel region this does nothing.
 *
 * @param[in] id: a single integer for the types of the error
 * @param[in] msg: the error message string
 * @param[in] file: the unit file name where this error is raised
 * @param[in] linenum: the line number in the file where this error is raised
 */

void mmc_defer_error(const int id, const char* msg, const char* file, const int linenum) {
#ifdef _OPENMP

    /* omp_in_parallel() is false in a region of one thread (OMP_NUM_THREADS=1), where the
       error was then dropped and the photon went on with a NaN position; omp_get_level()
       counts such regions, but it needs OpenMP 3.0, which MSVC (OpenMP 2.0) lacks: there the
       error is always recorded, which is harmless outside a region, as each simulation starts
       with mmc_error_reset */
#if _OPENMP >= 200805

    if (omp_get_level() == 0) {
        return;
    }

#endif

    #pragma omp critical(mmc_deferred_error)
    {
        if (mmc_deferred_id == 0) {
            snprintf(mmc_deferred_msg, sizeof(mmc_deferred_msg), "%s", msg ? msg : "unknown error");
            snprintf(mmc_deferred_file, sizeof(mmc_deferred_file), "%s", file ? file : "");
            mmc_deferred_line = linenum;
            mmc_deferred_id = (id != 0) ? id : -1;
        }
    }
#else
    (void)id;
    (void)msg;
    (void)file;
    (void)linenum;
#endif
}

/** @brief Return 1 if an error was raised in a parallel region and not raised again yet */

int mmc_error_pending(void) {
    return mmc_deferred_id != 0;
}

/** @brief Forget an error recorded in a parallel region, at the start of a simulation */

void mmc_error_reset(void) {
    mmc_deferred_id = 0;
}

/** @brief Raise again the error recorded in a parallel region, once the region has ended */

void mmc_raise_deferred(void) {
    /* copies of their own, not on the stack: pmmc throws the message pointer */
    static char msg[MAX_FULL_PATH], file[MAX_FULL_PATH];

    if (mmc_deferred_id != 0) {
        int id = mmc_deferred_id;

        memcpy(msg, mmc_deferred_msg, sizeof(msg));
        memcpy(file, mmc_deferred_file, sizeof(file));
        mmc_deferred_id = 0;
        mcx_error(id, msg, file, mmc_deferred_line);
    }
}

/**
 * @brief Error reporting function
 *
 * @param[in] id: a single integer for the types of the error
 * @param[in] msg: the error message string
 * @param[in] file: the unit file name where this error is raised
 * @param[in] linenum: the line number in the file where this error is raised
 */

void mcx_error(const int id, const char* msg, const char* file, const int linenum) {
#ifdef MCX_CONTAINER
    /* an error in a parallel region is raised again once the region has ended */
    mmc_defer_error(id, msg, file, linenum);
    /* throw outside of any omp critical section: an exception leaving one keeps its
       lock held, so the next error raised in the same mex/python session hangs */
    mmc_throw_exception(id, msg, file, linenum);
#else
    #pragma omp critical
    {
        if (id == MMC_INFO) {
            MMC_FPRINTF(stdout, "%s\n", msg);
        } else {
            MMC_FPRINTF(stdout, S_RED"\nMMC ERROR(%d):%s in unit %s:%d\n"S_RESET, id, msg, file, linenum);
        }

        exit(id);
    }
#endif
}

/**
 * @brief Function to test return value and raise an error
 *
 * @param[in] ret: function return value, non-zero means an error
 * @param[in] file: the unit file name where this error is raised
 * @param[in] linenum: the line number in the file where this error is raised
 */

void mcx_assert(const int ret, const char* file, const int linenum) {
    if (!ret) {
        mcx_error(-1, "input error", file, linenum);  /* ret is 0 here, which would exit as a success */
    }
}

#ifndef MCX_CONTAINER

/**
 * @brief Read simulation settings from a configuration file (.inp or .json)
 *
 * @param[in] fname: the name of the input file (.inp or .json)
 * @param[in] cfg: simulation configuration
 */

void mcx_readconfig(char* fname, mcconfig* cfg) {
    if (fname[0] == 0) {
        mcx_loadconfig(stdin, cfg);

        if (cfg->session[0] == '\0') {
            strcpy(cfg->session, "default");
        }
    } else {
        FILE* fp = fopen(fname, "rt");

        if (fp == NULL) {
            MMC_ERROR(-2, "can not load the specified config file");
        }

        if (strstr(fname, ".json") != NULL) {
            char* jbuf;
            int len;

            fclose(fp);
            fp = fopen(fname, "rb");
            fseek (fp, 0, SEEK_END);
            len = ftell(fp) + 1;
            jbuf = (char*)malloc(len);
            rewind(fp);

            if (fread(jbuf, len - 1, 1, fp) != 1) {
                MMC_ERROR(-2, "reading input file is terminated");
            }

            jbuf[len - 1] = '\0';

            if (mcx_loadfromjson(jbuf, cfg)) {
                fclose(fp);
                free(jbuf);
                MMC_ERROR(-9, "invalid JSON input file");
            }

            free(jbuf);
        } else {
            mcx_loadconfig(fp, cfg);
        }

        fclose(fp);

        if (cfg->session[0] == '\0') {
            strncpy(cfg->session, fname, MAX_SESSION_LENGTH - 1);
        }
    }
}





/**
 * @brief Write simulation settings to an inp file
 *
 * @param[in] fname: the name of the output file
 * @param[in] cfg: simulation configuration
 */

void mcx_writeconfig(char* fname, mcconfig* cfg) {
    if (fname[0] == 0) {
        mcx_saveconfig(stdout, cfg);
    } else {
        FILE* fp = fopen(fname, "wt");

        if (fp == NULL) {
            MMC_ERROR(-2, "can not write to the specified config file");
        }

        mcx_saveconfig(fp, cfg);
        fclose(fp);
    }
}

/**
 * @brief Load user inputs from a .inp input file
 *
 * This function loads user input from a simple text input format in a .inp extension
 *
 * @param[in] in: file handle to the .inp file
 * @param[in] cfg: simulation configuration
 */

void mcx_loadconfig(FILE* in, mcconfig* cfg) {
    int i, gates, srctype, itmp;
    size_t nphoton;
    float dtmp;
    char comment[MAX_FULL_PATH], *comm, srctypestr[MAX_SESSION_LENGTH] = {'\0'};

    if (in == stdin) {
        MMC_FPRINTF(stdout, "Please specify the total number of photons: [1000000]\n\t");
    }

    MMC_ASSERT(fscanf(in, "%zu", &(nphoton) ) == 1);

    if (cfg->nphoton == 0) {
        cfg->nphoton = nphoton;
    }

    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (in == stdin) {
        MMC_FPRINTF(stdout, ">> %zu\nPlease specify the random number generator seed: [123456789]\n\t", cfg->nphoton);
    }

    if (cfg->seed == 0x623F9A9E) {
        MMC_ASSERT(fscanf(in, "%d", &(cfg->seed) ) == 1);
    } else {
        MMC_ASSERT(fscanf(in, "%d", &itmp ) == 1);
    }

    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (in == stdin) {
        MMC_FPRINTF(stdout, ">> %d\nPlease specify the position of the source: [10 10 5]\n\t", cfg->seed);
    }

    MMC_ASSERT(fscanf(in, "%f %f %f", &(cfg->srcpos.x), &(cfg->srcpos.y), &(cfg->srcpos.z) ) == 3);
    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (in == stdin)
        MMC_FPRINTF(stdout, ">> %f %f %f\nPlease specify the normal direction of the source: [0 0 1]\n\t",
                    cfg->srcpos.x, cfg->srcpos.y, cfg->srcpos.z);

    MMC_ASSERT(fscanf(in, "%f %f %f", &(cfg->srcdir.x), &(cfg->srcdir.y), &(cfg->srcdir.z)));
    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (comm != NULL && sscanf(comm, "%f", &dtmp) == 1) {
        cfg->srcdir.w = dtmp;
    }

    if (in == stdin)
        MMC_FPRINTF(stdout, ">> %f %f %f %f\nPlease specify the time gates in seconds (start end step) [0.0 1e-9 1e-10]\n\t",
                    cfg->srcdir.x, cfg->srcdir.y, cfg->srcdir.z, cfg->srcdir.w);

    MMC_ASSERT(fscanf(in, "%f %f %f", &(cfg->tstart), &(cfg->tend), &(cfg->tstep) ) == 3);
    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (in == stdin)
        MMC_FPRINTF(stdout, ">> %f %f %f\nPlease specify the mesh file key {node,elem,velem,facenb}_key.dat :\n\t",
                    cfg->tstart, cfg->tend, cfg->tstep);

    if (cfg->tstart > cfg->tend || !(cfg->tstep > 0.f)) {
        MMC_ERROR(-9, "incorrect time gate settings");
    }

    if (cfg->tstep > cfg->tend - cfg->tstart) {
        cfg->tstep = cfg->tend - cfg->tstart;
    }

    gates = (int)((cfg->tend - cfg->tstart) / cfg->tstep + 0.5);
    /*if(cfg->maxgate>gates)*/
    cfg->maxgate = gates;

    MMC_ASSERT(fscanf(in, "%s", cfg->meshtag) == 1);  /* mesh_filenames adds the root folder to the mesh files */

    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (in == stdin) {
        MMC_FPRINTF(stdout, ">> %s\nPlease specify the index to the tetrahedral element enclosing the source [start from 1]:\n\t", cfg->meshtag);
    }

    MMC_ASSERT(fscanf(in, "%d", &(cfg->e0)) == 1);
    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (in == stdin) {
        MMC_FPRINTF(stdout, ">> %d\nPlease specify the total number of detectors and detector diameter (in mm):\n\t", cfg->e0);
    }

    MMC_ASSERT(fscanf(in, "%d %f", &(cfg->detnum), &(cfg->detradius)) == 2);
    comm = fgets(comment, MAX_PATH_LENGTH, in);

    if (in == stdin) {
        MMC_FPRINTF(stdout, ">> %d %f\n", cfg->detnum, cfg->detradius);
    }

    cfg->detpos = (float4*)malloc(sizeof(float4) * cfg->detnum);

    if (cfg->issavedet) {
        cfg->issavedet = (cfg->detpos > 0);
    }

    for (i = 0; i < cfg->detnum; i++) {
        if (in == stdin) {
            MMC_FPRINTF(stdout, "Please define detector #%d: x,y,z (in mm): [5 5 5 1]\n\t", i);
        }

        MMC_ASSERT(fscanf(in, "%f %f %f", &(cfg->detpos[i].x), &(cfg->detpos[i].y), &(cfg->detpos[i].z)) == 3);
        comm = fgets(comment, MAX_PATH_LENGTH, in);

        if (comm != NULL && sscanf(comm, "%f", &dtmp) == 1) {
            cfg->detpos[i].w = dtmp;
        } else {
            cfg->detpos[i].w = cfg->detradius;
        }

        if (in == stdin) {
            MMC_FPRINTF(stdout, ">> %f %f %f\n", cfg->detpos[i].x, cfg->detpos[i].y, cfg->detpos[i].z);
        }
    }

    if (in == stdin) {
        MMC_FPRINTF(stdout, "Please specify the source type [pencil|isotropic|cone|gaussian|planar|pattern|fourier|arcsine|disk|fourierx|fourierx2d|zgaussian|line|slit|pencilarray|pattern3d|hyperboloid|ring]:\n\t");
    }

    if (fscanf(in, "%s", srctypestr) == 1 && srctypestr[0]) {
        srctype = mcx_keylookup(srctypestr, srctypeid);

        if (srctype == -1) {
            MMC_ERROR(-6, "the specified source type is not supported");
        }

        if (srctype >= 0) {
            comm = fgets(comment, MAX_PATH_LENGTH, in);
            cfg->srctype = srctype;

            if (in == stdin) {
                MMC_FPRINTF(stdout, ">> %d\nPlease specify the source parameters set 1 (4 floating-points):\n\t", cfg->srctype);
            }

            MMC_ASSERT(fscanf(in, "%f %f %f %f", &(cfg->srcparam1.x), &(cfg->srcparam1.y), &(cfg->srcparam1.z), &(cfg->srcparam1.w)) == 4);
            comm = fgets(comment, MAX_PATH_LENGTH, in);

            if (in == stdin)
                MMC_FPRINTF(stdout, ">> %f %f %f %f\nPlease specify the source parameters set 2 (4 floating-points):\n\t",
                            cfg->srcparam1.x, cfg->srcparam1.y, cfg->srcparam1.z, cfg->srcparam1.w);

            if (fscanf(in, "%f %f %f %f", &(cfg->srcparam2.x), &(cfg->srcparam2.y), &(cfg->srcparam2.z), &(cfg->srcparam2.w)) == 4) {
                comm = fgets(comment, MAX_PATH_LENGTH, in);

                if (in == stdin) {
                    MMC_FPRINTF(stdout, ">> %f %f %f %f\n", cfg->srcparam2.x, cfg->srcparam2.y, cfg->srcparam2.z, cfg->srcparam2.w);
                }

                if (cfg->srctype == stPattern && cfg->srcparam1.w * cfg->srcparam2.w > 0) {
                    char srcpatternfile[MAX_PATH_LENGTH];
                    FILE* fp;

                    if (in == stdin) {
                        MMC_FPRINTF(stdout, "Please specify the number of source patterns and source pattern file name:\n\t");
                    }

                    if (cfg->srcpattern) {
                        free(cfg->srcpattern);
                    }

                    // in case only one parameter is provided, use the default srcnum value (1)
                    MMC_ASSERT(fscanf(in, "%s %d", srcpatternfile, &(cfg->srcnum)) >= 1);

                    if (cfg->srcnum < 1 || cfg->srcnum > 1000000) {
                        MMC_ERROR(-6, "the number of patterns must be between 1 and 1000000");
                    }

                    if (!(cfg->srcparam1.w >= 1.f && cfg->srcparam2.w >= 1.f && (double)cfg->srcparam1.w * cfg->srcparam2.w * cfg->srcnum < 2147483647.0)) {
                        MMC_ERROR(-6, "the pattern size, the 4th elements of srcparam1 and srcparam2, must be at least 1");
                    }

                    srcpatternlen = (size_t)((int)cfg->srcparam1.w * (int)cfg->srcparam2.w) * cfg->srcnum;

                    cfg->srcpattern = (float*)calloc((cfg->srcparam1.w * cfg->srcparam2.w * cfg->srcnum), sizeof(float));
                    comm = fgets(comment, MAX_PATH_LENGTH, in);
                    fp = fopen(srcpatternfile, "rb");

                    if (fp == NULL) {
                        MMC_ERROR(-6, "source pattern file can not be opened");
                    }

                    MMC_ASSERT(fread(cfg->srcpattern, cfg->srcparam1.w * cfg->srcparam2.w * cfg->srcnum, sizeof(float), fp) == sizeof(float));
                    fclose(fp);
                }
            }

            if (cfg->detnum == 1 && cfg->detpos[0].w == 0.0) {
                // only one detector and its radius is 0, indicates that we are using a wide-field detector
                if (in == stdin) {
                    MMC_FPRINTF(stdout, ">> \nPlease specify the detector parameters set 1 (4 floating-points):\n\t");
                }

                MMC_ASSERT(fscanf(in, "%f %f %f %f", &(cfg->detparam1.x), &(cfg->detparam1.y), &(cfg->detparam1.z), &(cfg->detparam1.w)) == 4);
                comm = fgets(comment, MAX_PATH_LENGTH, in);

                if (in == stdin)
                    MMC_FPRINTF(stdout, ">> %f %f %f %f\nPlease specify the detector parameters set 2 (4 floating-points):\n\t",
                                cfg->detparam1.x, cfg->detparam1.y, cfg->detparam1.z, cfg->detparam1.w);

                MMC_ASSERT(fscanf(in, "%f %f %f %f", &(cfg->detparam2.x), &(cfg->detparam2.y), &(cfg->detparam2.z), &(cfg->detparam2.w)) == 4);
                comm = fgets(comment, MAX_PATH_LENGTH, in);

                if (in == stdin) {
                    MMC_FPRINTF(stdout, ">> %f %f %f %f\n", cfg->detparam2.x, cfg->detparam2.y, cfg->detparam2.z, cfg->detparam2.w);
                }

                // only load detection pattern under replay mode
                if (cfg->seed == SEED_FROM_FILE && (cfg->outputtype == otWL || cfg->outputtype == otWP || cfg->outputtype == otJacobian) && cfg->detparam1.w * cfg->detparam2.w > 0) {
                    if (in == stdin) {
                        MMC_FPRINTF(stdout, "Please specify the detector pattern file name:\n\t");
                    }

                    char detpatternfile[MAX_PATH_LENGTH];
                    FILE* fp;

                    if (cfg->detpattern) {
                        free(cfg->detpattern);
                    }

                    cfg->detpattern = (float*)calloc((cfg->detparam1.w * cfg->detparam2.w), sizeof(float));
                    MMC_ASSERT(fscanf(in, "%s", detpatternfile) == 1);
                    comm = fgets(comment, MAX_PATH_LENGTH, in);
                    fp = fopen(detpatternfile, "rb");

                    if (fp == NULL) {
                        MMC_ERROR(-6, "detector pattern file can not be opened");
                    }

                    MMC_ASSERT(fread(cfg->detpattern, cfg->detparam1.w * cfg->detparam2.w, sizeof(float), fp) == sizeof(float));
                    fclose(fp);
                }
            }
        } else {
            return;
        }
    } else {
        return;
    }
}

/**
 * @brief Save simulation settings to an inp file
 *
 * @param[in] out: handle to the output file
 * @param[in] cfg: simulation configuration
 */

void mcx_saveconfig(FILE* out, mcconfig* cfg) {
    int i;

    MMC_FPRINTF(out, "%zu\n", (cfg->nphoton) );
    MMC_FPRINTF(out, "%d\n", (cfg->seed) );
    MMC_FPRINTF(out, "%f %f %f\n", (cfg->srcpos.x), (cfg->srcpos.y), (cfg->srcpos.z) );
    MMC_FPRINTF(out, "%f %f %f\n", (cfg->srcdir.x), (cfg->srcdir.y), (cfg->srcdir.z) );
    MMC_FPRINTF(out, "%f %f %f\n", (cfg->tstart), (cfg->tend), (cfg->tstep) );
    MMC_FPRINTF(out, "%f %d %d %d\n", (cfg->steps.x), (cfg->dim.x), (cfg->crop0.x), (cfg->crop1.x));
    MMC_FPRINTF(out, "%f %d %d %d\n", (cfg->steps.y), (cfg->dim.y), (cfg->crop0.y), (cfg->crop1.y));
    MMC_FPRINTF(out, "%f %d %d %d\n", (cfg->steps.z), (cfg->dim.z), (cfg->crop0.z), (cfg->crop1.z));
    MMC_FPRINTF(out, "%d", (cfg->medianum));

    for (i = 0; i < cfg->medianum; i++) {
        MMC_FPRINTF(out, "%f %f %f %f\n", (cfg->prop[i].mus), (cfg->prop[i].g), (cfg->prop[i].mua), (cfg->prop[i].n));
    }

    MMC_FPRINTF(out, "%d", (cfg->detnum));

    for (i = 0; i < cfg->detnum; i++) {
        MMC_FPRINTF(out, "%f %f %f %f\n", (cfg->detpos[i].x), (cfg->detpos[i].y), (cfg->detpos[i].z), (cfg->detpos[i].w));
    }
}



#endif

/**
 * @brief Convert a column-major (MATLAB/FORTRAN) array to a row-major (C/C++) array
 *
 * @param[in,out] vol: a 3D array (wrapped in 1D) to be converted
 * @param[in] dim: the dimensions of the 3D array
 */

void  mcx_convertcol2row(unsigned int** vol, uint3* dim) {
    uint x, y, z;
    unsigned int dimxy, dimyz;
    unsigned int* newvol = NULL;

    if (*vol == NULL || dim->x == 0 || dim->y == 0 || dim->z == 0) {
        return;
    }

    newvol = (unsigned int*)malloc(sizeof(unsigned int) * dim->x * dim->y * dim->z);
    dimxy = dim->x * dim->y;
    dimyz = dim->y * dim->z;

    for (z = 0; z < dim->z; z++)
        for (y = 0; y < dim->y; y++)
            for (x = 0; x < dim->x; x++) {
                newvol[x * dimyz + y * dim->z + z] = (*vol)[z * dimxy + y * dim->x + x];
            }

    free(*vol);
    *vol = newvol;
}

/**
 * @brief Convert a column-major (MATLAB/FORTRAN) array to a row-major (C/C++) array
 *
 * @param[in,out] vol: a 3D array (wrapped in 1D) to be converted
 * @param[in] dim: the dimensions of the 3D array
 */

void  mcx_convertcol2row4d(unsigned int** vol, uint4* dim) {
    uint x, y, z, w;
    unsigned int dimxyz, dimyzw, dimxy, dimzw;
    unsigned int* newvol = NULL;

    if (*vol == NULL || dim->x == 0 || dim->y == 0 || dim->z == 0 || dim->w == 0) {
        return;
    }

    newvol = (unsigned int*)malloc(sizeof(unsigned int) * dim->x * dim->y * dim->z * dim->w);
    dimxyz = dim->x * dim->y * dim->z;
    dimyzw = dim->y * dim->z * dim->w;
    dimxy = dim->x * dim->y;
    dimzw = dim->z * dim->w;

    for (w = 0; w < dim->w; w++)
        for (z = 0; z < dim->z; z++)
            for (y = 0; y < dim->y; y++)
                for (x = 0; x < dim->x; x++) {
                    newvol[x * dimyzw + y * dimzw + z * dim->w + w] = (*vol)[w * dimxyz + z * dimxy + y * dim->x + x];
                }

    free(*vol);
    *vol = newvol;
}

#ifndef MCX_CONTAINER


#endif

/**
 * @brief Parse the debug flag in the letter format
 *
 * The debug flag following the -D can be either a string format, or numerical format.
 * This function converts the string debug flags into number format
 *
 * @param[in] debugopt: string following the -D parameter
 * @param[out] debugflag: the numerical format of the debug flag
 */

int mcx_parsedebugopt(char* debugopt, const char* debugflag) {
    char* c = debugopt, *p;
    int debuglevel = 0;

    while (*c) {
        p = strchr((char*)debugflag, ((*c <= 'z' && *c >= 'a') ? *c - 'a' + 'A' : *c) );

        if (p != NULL) {
            debuglevel |= (1 << (p - debugflag));
        }

        c++;
    }

    return debuglevel;
}


/**
 * @brief Flush command line output
 *
 * @param[in] out: the stream to be flushed
 */

void mcx_fflush(FILE* out) {
#if defined(MCX_CONTAINER) && (defined(MATLAB_MEX_FILE) || defined(OCTAVE_API_VERSION_NUMBER))
    mcx_matlab_flush();
#elif defined(PYBIND11_VERSION_MAJOR)
    mcx_python_flush();
#else
    fflush(out);
#endif
}

/** 1 after -l none: the log goes to the null device, and the progress bar, drawn on the terminal, is dropped */
static int mcx_lognull = 0;

/** 1 if a -l argument names the null device: 'none' (any case), or 'NUL' or '/dev/null' on every OS */
static int mcx_isnulllog(const char* arg) {
    const char* names[] = {"none", "nul"};
    int i, j;

    if (arg == NULL) {
        return 0;
    }

    if (strcmp(arg, "/dev/null") == 0) {
        return 1;
    }

    for (i = 0; i < 2; i++) {
        for (j = 0; names[i][j] && tolower((unsigned char)arg[j]) == names[i][j]; j++);

        if (names[i][j] == '\0' && arg[j] == '\0') {
            return 1;
        }
    }

    return 0;
}

/**
 * @brief Print a progress bar
 *
 * When -D P is specified, this function prints and update a progress bar.
 *
 * @param[in] n: the number of completed photons
 * @param[in] cfg: simulation configuration
 */

void mcx_progressbar(float percent) {
    if (mcx_lognull) {
        return;
    }

    unsigned int percentage, j, colwidth = 79;
    static unsigned int oldmarker = 0xFFFFFFFF;

#ifndef MCX_CONTAINER
#ifdef TIOCGWINSZ
    struct winsize ttys = {0, 0, 0, 0};
    ioctl(0, TIOCGWINSZ, &ttys);
    colwidth = ttys.ws_col;
#elif defined(NCURSES_CONST)
    colwidth = tgetnum("co");
#endif

    if (colwidth == 0) {
        colwidth = 79;
    }

#endif

    percent = MIN(percent, 1.f);

    percentage = percent * (colwidth - 18);

    if (percentage != oldmarker) {
        if (percent != -0.f)
            for (j = 0; j < colwidth; j++) {
                MMC_FPRINTF(stdout, "\b");
            }

        oldmarker = percentage;
        MMC_FPRINTF(stdout, S_YELLOW"Progress: [");

        for (j = 0; j < percentage; j++) {
            MMC_FPRINTF(stdout, "=");
        }

        MMC_FPRINTF(stdout, (percentage < colwidth - 18) ? ">" : "=");

        for (j = percentage; j < colwidth - 18; j++) {
            MMC_FPRINTF(stdout, " ");
        }

        MMC_FPRINTF(stdout, "] %3d%%" S_RESET, (int)(percent * 100));

        mcx_fflush(stdout);
    }
}

#ifndef MCX_CONTAINER

/**
 * @brief Function to read a single parameter value followed by a command line option
 *
 * This function reads different types of parameter values following a command line option.
 *
 * @param[in] argc: the number of total command line parameters
 * @param[in] argv: the pointer to all command line options
 * @param[in] id: which parameter to be parsed
 * @param[out] output: the pointer to which the parsed value to be written
 * @param[in] type: the type of data support char, int, float, string, bytenumlist, floatlist
 */

int mcx_readarg(int argc, char* argv[], int id, void* output, const char* type) {
    /*
        when a binary option is given without a following number (0~1),
        we assume it is 1
    */
    if (strcmp(type, "bool") == 0 && (id >= argc - 1 || (argv[id + 1][0] < '0' || argv[id + 1][0] > '9'))) {
        *((char*)output) = 1;
        return id;
    }

    if (id < argc - 1) {
        if (strcmp(type, "bool") == 0) {
            *((char*)output) = atoi(argv[id + 1]);
        } else if (strcmp(type, "char") == 0) {
            *((char*)output) = argv[id + 1][0];
        } else if (strcmp(type, "int") == 0) {
            *((int*)output) = atoi(argv[id + 1]);
        } else if (strcmp(type, "float") == 0) {
            *((float*)output) = atof(argv[id + 1]);
        } else if (strcmp(type, "string") == 0) {
            strcpy((char*)output, argv[id + 1]);
        } else if (strcmp(type, "bytenumlist") == 0) {
            char* nexttok, *numlist = (char*)output;
            int len = 0, i;
            nexttok = strtok(argv[id + 1], " ,;");

            while (nexttok) {
                if (len >= MAX_DEVICE - 1) { /* room for the terminating zero */
                    break;
                }

                numlist[len++] = (char)(atoi(nexttok)); /*device id<256*/

                for (i = 0; i < len - 1; i++) /* remove duplicaetd ids */
                    if (numlist[i] == numlist[len - 1]) {
                        numlist[--len] = '\0';
                        break;
                    }

                nexttok = strtok(NULL, " ,;");
                /*if(len>=MAX_DEVICE) break;*/
            }
        } else if (strcmp(type, "floatlist") == 0) {
            char* nexttok;
            float* numlist = (float*)output;
            int len = 0;
            nexttok = strtok(argv[id + 1], " ,;");

            while (nexttok) {
                if (len >= MAX_DEVICE) { /* the lists read this way are MAX_DEVICE long */
                    break;
                }

                numlist[len++] = atof(nexttok); /*device id<256*/
                nexttok = strtok(NULL, " ,;");
            }
        }
    } else {
        MMC_ERROR(-1, "incomplete input");
    }

    return id + 1;
}

/**
 * @brief Reads the string value that follows a command line option into a
 * buffer of len bytes.
 *
 * mcx_readarg's "string" type has no size to go by and copies whatever it is
 * given -- a long -s overran the 64-byte session name into the fields after
 * it.  This one refuses a value that does not fit instead.
 */
static int mcx_readstrarg(int argc, char* argv[], int id, char* output, size_t len) {
    if (id >= argc - 1) {
        MMC_ERROR(-1, "incomplete input");
    }

    if (strlen(argv[id + 1]) >= len) {
        char msg[MAX_PATH_LENGTH];
        snprintf(msg, MAX_PATH_LENGTH, "the value given to %s is too long (at most %u characters)", argv[id], (unsigned int)(len - 1));
        MMC_ERROR(-1, msg);
    }

    strcpy(output, argv[id + 1]);
    return id + 1;
}

#endif

/**
 * @brief Test if a long command line option is supported
 *
 * This function returns 1 if a long option is found, and 0 otherwise
 *
 * @param[in] opt: the long command line option string
 */

int mcx_remap(char* opt) {
    int i = 0;

    while (shortopt[i] != '\0') {
        if (strcmp(opt, fullopt[i]) == 0) {
            opt[1] = shortopt[i];

            if (shortopt[i] != '-') {
                opt[2] = '\0';
            }

            return 0;
        }

        i++;
    }

    return 1;
}

/**
 * @brief Look up a single character in a string
 *
 * @param[in] key: character to be looked up
 * @param[out] index: the dictionary string where the char is searched
 * @return if found, return 0; otherwise, return 1
 */

int mcx_lookupindex(char* key, const char* index) {
    int i = 0;

    while (index[i] != '\0') {
        if (tolower(*key) == index[i]) {
            *key = i;
            return 0;
        }

        i++;
    }

    return 1;
}

/**
 * @brief Look up a string in a string list and return the index
 *
 * @param[in] key: string to be looked up
 * @param[out] table: the dictionary where the string is searched
 * @return if found, return the index of the string in the dictionary, otherwise -1.
 */

int mcx_keylookup(char* origkey, const char* table[]) {
    int i = 0;

    if (origkey == NULL) {    /* not a string */
        return -1;
    }

    char* key = malloc(strlen(origkey) + 1);
    memcpy(key, origkey, strlen(origkey) + 1);

    while (key[i]) {
        key[i] = tolower(key[i]);
        i++;
    }

    i = 0;

    while (table[i] && table[i][0] != '\0') {
        if (strcmp(key, table[i]) == 0) {
            free(key);
            return i;
        }

        i++;
    }

    free(key);
    return -1;
}

int mcx_isbinstr(const char* str) {
    int i, len = strlen(str);

    if (len == 0) {
        return 0;
    }

    for (i = 0; i < len; i++)
        if (str[i] != '0' && str[i] != '1') {
            return 0;
        }

    return 1;
}

/**
 * @brief Test if a -G/cfg.gpuid string selects a device by its name
 *
 * Besides a device number and a string of 0s and 1s (a mask of the devices to
 * use), -G/cfg.gpuid accepts a device name pattern "name" or "name:N": the
 * first, or the N-th (1-based), device whose name contains "name", ignoring
 * case, in the order -L lists them, e.g. "4070", "titan:2" or "radeon"
 *
 * @param[in] str: the string to be tested, such as cfg->deviceid
 * @return 1 if the string is a device name pattern, 0 if it is a 0/1 mask or empty
 */

int mcx_isdevicename(const char* str) {
    int i;

    /* a mask is not always terminated within MAX_DEVICE, and once the devices are
       selected, cfg->deviceid holds their 1-based numbers, which are not printable */
    for (i = 0; i < MAX_DEVICE && str[i]; i++)
        if (str[i] != '0' && str[i] != '1' && isprint((unsigned char)str[i])) {
            return 1;
        }

    return 0;
}

/**
 * @brief Test if a -G command line value is a device number
 *
 * An integer from -MAX_DEVICE to MAX_DEVICE is a device number (-1: the CPU,
 * where supported); a larger one, such as 4070, is a device name pattern
 *
 * @param[in] str: the -G value
 */

int mcx_isdeviceindex(const char* str) {
    char* end = NULL;
    long id;

    if (str == NULL || str[0] == '\0') {
        return 1;  /* let the number parser report the missing value */
    }

    id = strtol(str, &end, 10);
    return (*end == '\0' && id >= -MAX_DEVICE && id <= MAX_DEVICE);
}

/**
 * @brief Read the device name and the match number N of a device name pattern
 *
 * @param[in] pattern: the device name pattern "name" or "name:N"
 * @param[out] namelen: the length of the name, the text before the last ':'
 * @return N, or 1 if the pattern has no ':N'
 */

static int mcx_devicenamenth(const char* pattern, size_t* namelen) {
    const char* colon = strrchr(pattern, ':');
    char* end = NULL;
    long nth;

    *namelen = strlen(pattern);

    if (colon == NULL) {
        return 1;
    }

    nth = strtol(colon + 1, &end, 10);

    if (colon[1] == '\0' || *end != '\0' || nth < 1 || nth > MAX_DEVICE) {
        MMC_ERROR(-2, "a device name pattern 'name:N' (-G/gpuid) needs a positive number N after ':'");
    }

    *namelen = colon - pattern;
    return (int)nth;
}

/**
 * @brief Test if a device is the one a device name pattern selects
 *
 * Called for each device, in the order -L lists them
 *
 * @param[in] pattern: the device name pattern "name" or "name:N" (see mcx_isdevicename)
 * @param[in] devname: the name of the device
 * @param[in,out] nmatched: how many devices matched the name so far; 0 before the first device
 * @return 1 if this is the device to use, 0 otherwise
 */

int mcx_devicenamematch(const char* pattern, const char* devname, int* nmatched) {
    size_t len, i, j;
    int nth = mcx_devicenamenth(pattern, &len), found = (len == 0);

    for (i = 0; !found && devname[i]; i++) {
        for (j = 0; j < len && devname[i + j] && tolower((unsigned char)devname[i + j]) == tolower((unsigned char)pattern[j]); j++);

        found = (j == len);
    }

    return (found && ++(*nmatched) == nth);
}

/**
 * @brief Report an error if a device name pattern selected no device
 *
 * @param[in] pattern: the device name pattern "name" or "name:N"
 * @param[in] nmatched: how many devices matched the name, counted by mcx_devicenamematch
 */

void mcx_devicenamecheck(const char* pattern, int nmatched) {
    size_t len;
    char msg[MAX_DEVICE + 128];

    if (nmatched < mcx_devicenamenth(pattern, &len)) {
        if (nmatched == 0) {
            snprintf(msg, sizeof(msg), "no device has '%.*s' in its name (-G/gpuid '%s'); -L lists the devices", (int)len, pattern, pattern);
        } else {
            snprintf(msg, sizeof(msg), "only %d device(s) have '%.*s' in their names, too few for -G/gpuid '%s'; -L lists the devices", nmatched, (int)len, pattern, pattern);
        }

        MMC_ERROR(-2, msg);
    }
}

/**
 * @brief Convert a row-major (C/C++) array to a column-major (MATLAB/FORTRAN) array
 *
 * @param[in,out] vol: a 3D array (wrapped in 1D) to be converted
 * @param[in] dim: the dimensions of the 3D array
 */

void  mcx_convertrow2col(float* vol, uint3* dim) {
    uint x, y, z;
    unsigned int dimxy, dimyz;
    float* newvol = NULL;

    if (vol == NULL || dim->x == 0 || dim->y == 0 || dim->z == 0) {
        return;
    }

    newvol = (float*)malloc(sizeof(float) * dim->x * dim->y * dim->z);
    dimxy = dim->x * dim->y;
    dimyz = dim->y * dim->z;

    for (x = 0; x < dim->x; x++)
        for (y = 0; y < dim->y; y++)
            for (z = 0; z < dim->z; z++) {
                newvol[z * dimxy + y * dim->x + x] = vol[x * dimyz + y * dim->z + z];
            }

    memcpy(vol, newvol, sizeof(float) * dim->x * dim->y * dim->z);
    free(newvol);
}

/**
 * @brief Select a ray-tracer that the chosen backend implements
 *
 * The GPU backends only implement the branchless Badouel tracers; -G -1 (gpuid > MAX_DEVICE)
 * runs on the CPU, as -c sse does, which supports all tracers. Called by both the command
 * line (mcx_validatecfg) and mmclab/pmmc (mmc_validate_config): a GPU kernel compiled for
 * any other tracer moves the photons but deposits nothing, and the normalized output is NaN.
 */

void mmc_gpu_method(mcconfig* cfg) {
    if (cfg->compute != cbSSE && cfg->gpuid <= MAX_DEVICE && (cfg->method != rtBLBadouelGrid && cfg->method != rtBLBadouel)) {
        cfg->method = rtBLBadouel;
    }

#ifndef MMC_USE_SSE

    /* without SSE (e.g. arm64), the CPU only has the Plucker tracer, for -c sse as for -G -1 */
    if (cfg->gpuid > MAX_DEVICE || cfg->compute == cbSSE) {
        /* the dual-grid output (the default of the GPU builds) needs the SSE tracer: say that the
           output is on the mesh instead, which was returned silently in place of the grid; not
           when only dumping the input, which --dumpjson - writes to the stdout the log shares */
        if (cfg->method == rtBLBadouelGrid && !cfg->isdumpjson) {
            MMC_FPRINTF(cfg->flog, S_RED "WARNING: this CPU build has no dual-grid ray-tracer (it needs SSE): the CPU uses the Plucker tracer, and the output is on the mesh, not the grid; use the OpenCL backend for the grid output\n" S_RESET);
        }

        cfg->method = rtPlucker;
    }

#endif
}

/**
 * @brief Validate all input fields, and warn incompatible inputs
 *
 * Perform self-checking and raise exceptions or warnings when input error is detected
 *
 * @param[in,out] cfg: the simulation configuration structure
 */

void mcx_validatecfg(mcconfig* cfg) {
    int i;

    /* the detected-photon record holds the exit position and direction only for 1 or 2; any other
       value wrote them past the end of the record */
    if (cfg->issaveexit < 0 || cfg->issaveexit > 2) {
        MMC_ERROR(-1, "DoSaveExit (-x) must be 0, 1 or 2");
    }

    /* the replay outputs read the replayed photons' weights and times: an OutputType from the JSON
       input is only known here, after the command-line check in mcx_parsecmd */
    if ((cfg->outputtype == otJacobian || cfg->outputtype == otWL || cfg->outputtype == otWP) && cfg->seed != SEED_FROM_FILE) {
        MMC_ERROR(-1, "Jacobian output is only valid in the replay mode. Please give an mch file after '-E'.");
    }

    /* the length unit scales the optical properties and the path lengths: a negative one gave
       negative coefficients and normalizers, and OptiX read out of bounds */
    if (!isfinite(cfg->unitinmm) || cfg->unitinmm <= 0.f) {
        MMC_ERROR(-1, "the length unit (-u/--unitinmm, Mesh.LengthUnit) must be positive");
    }

    /* the optical properties the kernel divides by and takes logarithms of: a
       refractive index of nought (a "1.37" written as a string reads as 0) or
       an infinite scattering coefficient has every photon step forever; so does an index ratio whose square
       overflows a float in the Fresnel and Snell terms (n=1e30 outside a tissue of n=1.37) */
    for (uint i = 0; i < cfg->medianum; i++) {
        if (!isfinite(cfg->prop[i].mua) || !isfinite(cfg->prop[i].mus) || !isfinite(cfg->prop[i].g) || !isfinite(cfg->prop[i].n) ||
                cfg->prop[i].mua < 0.f || cfg->prop[i].mus < 0.f || cfg->prop[i].n < 1e-6f || cfg->prop[i].n > 1e6f || fabsf(cfg->prop[i].g) > 1.f) {
            char msg[MAX_PATH_LENGTH];
            snprintf(msg, MAX_PATH_LENGTH, "medium %u: mua and mus must be finite and non-negative, g within [-1,1], and n within [1e-6,1e6] (got %g %g %g %g)",
                     i, cfg->prop[i].mua, cfg->prop[i].mus, cfg->prop[i].g, cfg->prop[i].n);
            MMC_ERROR(-1, msg);
        }
    }

    if (cfg->nphoton <= 0) {
        MMC_ERROR(-2, "cfg.nphoton must be a positive number");
    }

    if (cfg->tstart > cfg->tend || !(cfg->tstep > 0.f)) {
        MMC_ERROR(-2, "incorrect time gate settings or missing tstart/tend/tstep fields");
    }

    if (cfg->tstep > cfg->tend - cfg->tstart) {
        cfg->tstep = cfg->tend - cfg->tstart;
    }

    if (cfg->steps.x != cfg->steps.y || cfg->steps.y != cfg->steps.z) {
        MMC_ERROR(-2, "MMC dual-grid algorithm currently does not support anisotropic voxels");
    }

    if (fabs(cfg->srcdir.x * cfg->srcdir.x + cfg->srcdir.y * cfg->srcdir.y + cfg->srcdir.z * cfg->srcdir.z - 1.f) > 1e-4) {
        MMC_ERROR(-2, "field 'srcdir' must be a unitary vector (tolerance is 1e-4)");
    }

    if (cfg->tend <= cfg->tstart) {
        MMC_ERROR(-2, "field 'tend' must be greater than field 'tstart'");
    }

    cfg->maxgate = (int)((cfg->tend - cfg->tstart) / cfg->tstep + 0.5);
    cfg->tend = cfg->tstart + cfg->tstep * cfg->maxgate;

    if ((cfg->srctype == stPattern || cfg->srctype == stPattern3D) && cfg->srcpattern == NULL) {
        MMC_ERROR(-2, "the 'srcpattern' field can not be empty when your 'srctype' is 'pattern' or 'pattern3d'");
    }

    /* only a pattern source has more than one pattern sharing its photons; any
       other source tallies, and normalizes, a single solution */
    if (cfg->srctype != stPattern) {
        cfg->srcnum = 1;
    }

    /* launchphoton picks a pattern pixel from the integer parts of these sizes:
       one below 1 (a size given as a string reads as 0) indexes before the
       pattern, and sizes the pattern data do not cover index past it */
    if (cfg->srctype == stPattern || cfg->srctype == stPattern3D) {
        double need;

        if (cfg->srctype == stPattern) {
            /* below 2^31 too: launchphoton casts them to int, and (int) of a
               larger float is not a number of pixels */
            if (!(cfg->srcparam1.w >= 1.f && cfg->srcparam2.w >= 1.f && cfg->srcparam1.w < 2147483648.f && cfg->srcparam2.w < 2147483648.f)) {
                MMC_ERROR(-2, "a pattern source needs the pattern size, the 4th elements of srcparam1 and srcparam2, to be between 1 and 2^31");
            }

            need = floor(cfg->srcparam1.w) * floor(cfg->srcparam2.w) * cfg->srcnum;
        } else {
            if (!(cfg->srcparam1.x >= 1.f && cfg->srcparam1.y >= 1.f && cfg->srcparam1.z >= 1.f &&
                    cfg->srcparam1.x < 2147483648.f && cfg->srcparam1.y < 2147483648.f && cfg->srcparam1.z < 2147483648.f)) {
                MMC_ERROR(-2, "a pattern3d source needs the pattern size, the first 3 elements of srcparam1, to be between 1 and 2^31");
            }

            need = floor(cfg->srcparam1.x) * floor(cfg->srcparam1.y) * floor(cfg->srcparam1.z);
        }

        if (srcpatternlen > 0 && need > (double)srcpatternlen) {
            MMC_ERROR(-2, "the source pattern has fewer elements than its size times SrcNum");
        }
    }

    if (cfg->srcnum > 1 && cfg->seed == SEED_FROM_FILE) {
        MMC_ERROR(-2, "multiple source simulation is currently not supported under replay mode");
    }

    if (cfg->seed < 0 && cfg->seed != SEED_FROM_FILE) {
        cfg->seed = time(NULL);
    }

    mmc_gpu_method(cfg);

    if (cfg->method == rtBLBadouelGrid) {
        cfg->basisorder = 0;
    }

    if (cfg->implicit && cfg->compute == cbOptiX) {
        MMC_ERROR(-2, "Implicit MMC is not supported by the OptiX backend, please use the CPU, OpenCL or CUDA");
    }

    /* a 0/1 mask: '\0' marks the unused devices; a device name pattern ("4070") stays as is */
    if (!mcx_isdevicename(cfg->deviceid)) {
        for (i = 0; i < MAX_DEVICE; i++)
            if (cfg->deviceid[i] == '0') {
                cfg->deviceid[i] = '\0';
            }
    }
}

/**
 * @brief Initialize the replay data structure from detected photon data - in embedded mode (MATLAB/Python)
 *
 * Computes the detected weight w = exp(-sum mua*L) and the time of flight of each replayed
 * photon from its partial paths L (in mesh units, as saved by the baseline run). It must be
 * called after mesh_validate, which converts the media of the mesh to 1/(mesh unit), so that
 * mua*L needs no unitinmm factor, the same as mesh_loadseedfile in the mmc binary and
 * mcx_replayinit in MCX (called after mcx_preprocess).
 *
 * @param[in,out] cfg: simulation configuration
 * @param[in] med: the media, medium 0 (background) first, mua in 1/(mesh unit) (mesh->med after mesh_validate)
 * @param[in] medianum: the number of media in med, including medium 0 (mesh->prop + 1)
 * @param[in] detps: detected photon data
 * @param[in] dimdetps: the dimension vector of the detected photon data
 * @param[in] seedbyte: the number of bytes per RNG seed
 */

void mcx_replayinit(mcconfig* cfg, const medium* med, int medianum, float* detps, int dimdetps[2], int seedbyte) {
    int i, j, hasdetid = 0, offset;
    float plen;

    if (cfg->seed == SEED_FROM_FILE && detps == NULL) {
        MMC_ERROR(-6, "you give cfg.seed for replay, but did not specify cfg.detphotons.\nPlease define it as the detphoton output from the baseline simulation\n");
    }

    if (detps == NULL || cfg->seed != SEED_FROM_FILE) {
        return;
    }

    if (cfg->nphoton != dimdetps[1]) {
        MMC_ERROR(-6, "the column numbers of detphotons and seed do not match\n");
    }

    if (seedbyte == 0) {
        MMC_ERROR(-6, "the seed input is empty");
    }

    hasdetid = SAVE_DETID(cfg->savedetflag);
    offset = SAVE_NSCAT(cfg->savedetflag) * (medianum - 1);

    if (((!hasdetid) && cfg->detnum > 1) || !SAVE_PPATH(cfg->savedetflag)) {
        MMC_ERROR(-6, "please rerun the baseline simulation and save detector ID (D) and partial-path (P) using cfg.savedetflag='dp' ");
    }

    if (med == NULL || medianum < 2) {
        MMC_ERROR(-6, "the replay needs the optical properties of the media ('prop')");
    }

    if (dimdetps[0] < hasdetid + offset + medianum - 1) {
        MMC_ERROR(-6, "cfg.detphotons has fewer rows than detector ID, scattering counts and partial paths of all media; was the baseline run made with the same media?");
    }

    cfg->replayweight = (float*) malloc(cfg->nphoton * sizeof(float));
    cfg->replaytime = (float*) calloc(cfg->nphoton, sizeof(float));

    cfg->nphoton = 0;

    for (i = 0; i < dimdetps[1]; i++) {
        if (cfg->replaydet <= 0 || cfg->replaydet == (int) (detps[i * dimdetps[0]])) {
            if (i != cfg->nphoton) {
                memcpy((char*) (cfg->photonseed) + cfg->nphoton * seedbyte,
                       (char*) (cfg->photonseed) + i * seedbyte,
                       seedbyte);
            }

            cfg->replayweight[cfg->nphoton] = 1.f;
            cfg->replaytime[cfg->nphoton] = 0.f;

            for (j = hasdetid; j < medianum - 1 + hasdetid; j++) {
                plen = detps[i * dimdetps[0] + offset + j];   /* in mesh units, as is 1/mua */
                cfg->replayweight[cfg->nphoton] *= expf(-med[j - hasdetid + 1].mua * plen);
                cfg->replaytime[cfg->nphoton] += plen * cfg->unitinmm * R_C0 * med[j - hasdetid + 1].n;
            }

            if (cfg->replaytime[cfg->nphoton] < cfg->tstart
                    || cfg->replaytime[cfg->nphoton] > cfg->tend) { /*need to consider -g*/
                continue;
            }

            cfg->nphoton++;
        }
    }

    cfg->replayweight = (float*) realloc(cfg->replayweight, cfg->nphoton * sizeof(float));
    cfg->replaytime = (float*) realloc(cfg->replaytime, cfg->nphoton * sizeof(float));
}

/**
 * @brief Validate all input fields, and warn incompatible inputs
 *
 * Perform self-checking and raise exceptions or warnings when input error is detected
 *
 * The replay data (detphotons) are processed later by mcx_replayinit, after mesh_validate.
 *
 * @param[in,out] cfg: the simulation configuration structure
 * @param[in] detps: detected photon data for replay (cfg.detphotons), or NULL
 */

void mmc_validate_config(mcconfig* cfg, float* detps) {
    if (cfg->nphoton <= 0) {
        MMC_ERROR(999, "cfg.nphoton must be a positive number");
    }

    if (!isfinite(cfg->unitinmm) || cfg->unitinmm <= 0.f) {
        MMC_ERROR(999, "cfg.unitinmm must be positive");
    }

    if (cfg->tstart > cfg->tend || !(cfg->tstep > 0.f)) {
        MMC_ERROR(999, "incorrect time gate settings or missing tstart/tend/tstep fields");
    }

    if (cfg->tstep > cfg->tend - cfg->tstart) {
        cfg->tstep = cfg->tend - cfg->tstart;
    }

    if (ABS(cfg->srcdir.x * cfg->srcdir.x + cfg->srcdir.y * cfg->srcdir.y + cfg->srcdir.z * cfg->srcdir.z - 1.f) > 1e-5) {
        MMC_ERROR(999, "field 'srcdir' must be a unitary vector");
    }

    if (cfg->tend <= cfg->tstart) {
        MMC_ERROR(999, "field 'tend' must be greater than field 'tstart'");
    }

    cfg->maxgate = (int)((cfg->tend - cfg->tstart) / cfg->tstep + 0.5);
    cfg->tend = cfg->tstart + cfg->tstep * cfg->maxgate;

    mmc_gpu_method(cfg);

    if (cfg->srctype == stPattern && cfg->srcpattern == NULL) {
        MMC_ERROR(999, "the 'srcpattern' field can not be empty when your 'srctype' is 'pattern'");
    }

    if (cfg->srcnum > 1 && cfg->seed == SEED_FROM_FILE) {
        MMC_ERROR(999, "multiple source simulation is currently not supported under replay mode");
    }

    if (cfg->extrasrclen > 0 && cfg->srcid > cfg->extrasrclen) {
        MMC_ERROR(-4, "srcid exceeds total defined source count");
    }

    /* Mesh-mode adjoint Jacobian needs nodal fluence (basisorder=1) so that
     * phi(node) is well-defined and ∇φ is non-zero inside each tet. */
    if (MCX_IS_ADJOINT_TYPE(cfg->outputtype) && cfg->method != rtBLBadouelGrid && cfg->basisorder != 1) {
        MMC_ERROR(-4, "mesh-mode adjoint Jacobian requires basisorder=1 (nodal fluence); "
                  "use cfg.method='grid' or set cfg.basisorder=1");
    }

    cfg->his.unitinmm = cfg->unitinmm;

    if (cfg->steps.x != cfg->steps.y || cfg->steps.y != cfg->steps.z) {
        MMC_ERROR(999, "MMC dual-grid algorithm currently does not support anisotropic voxels");
    }

    if (cfg->issavedet && cfg->detnum == 0 && cfg->isextdet == 0) {
        cfg->issavedet = 0;
    }

    if (cfg->seed < 0 && cfg->seed != SEED_FROM_FILE) {
        cfg->seed = time(NULL);
    }

    if (cfg->issavedet == 0) {
        cfg->ismomentum = 0;
        cfg->issaveexit = 0;
    }

    cfg->his.detnum = cfg->detnum;
    cfg->his.colcount = (1 + (cfg->ismomentum > 0)) * cfg->his.maxmedia + (cfg->issaveexit > 0) * 6 + 1;

    /* the replay weights need the media in 1/(mesh unit): mcx_replayinit runs after mesh_validate */
    if (cfg->seed == SEED_FROM_FILE && detps == NULL) {
        MMC_ERROR(-6, "you give cfg.seed for replay, but did not specify cfg.detphotons.\nPlease define it as the detphoton output from the baseline simulation\n");
    }
}

/**
 * @brief Preprocess configuration and set option dependency
 *
 * This function preprocess the user input and set dependent flags
 *
 * @param[in,out] cfg: simulation configuration
 */

void mcx_prep(mcconfig* cfg) {
    if (cfg->extrasrclen > 0 && cfg->srcid > cfg->extrasrclen) {
        MMC_ERROR(-4, "srcid exceeds total defined source count");
    }

    if (cfg->issavedet && cfg->detnum == 0 && cfg->isextdet == 0) {
        cfg->issavedet = 0;
    }

    if (cfg->issavedet == 0) {
        cfg->ismomentum = 0;
        cfg->issaveexit = 0;
    }

    cfg->savedetflag = 0x47;

    if (cfg->ismomentum) {
        cfg->savedetflag = SET_SAVE_MOM(cfg->savedetflag);
    }

    if (cfg->issaveexit) {
        cfg->savedetflag = SET_SAVE_PEXIT(cfg->savedetflag);
        cfg->savedetflag = SET_SAVE_VEXIT(cfg->savedetflag);
    }

    /**
     * Append detectors as reversed sources for adjoint / srcid=-2 mode.
     * In the mex containers (mmclab/pmmc), the host wrapper builds srcdata
     * BEFORE mmc_prep is called, in which case cfg->srcdata is already
     * populated; we detect that and skip to avoid double-appending. The
     * standalone mmc binary relies on this block.
     *
     * Convention (matches mmclab.cpp / pmmc.cpp):
     *   srcdata[0..Ns-1]        : forward sources (copy of cfg->srcpos/srcdir)
     *   srcdata[Ns..Ns+Nd-1]    : detector-as-adjoint sources
     */
    if ((MCX_IS_ADJOINT_TYPE(cfg->outputtype) || cfg->srcid == -2) && cfg->seed != SEED_FROM_FILE
            && cfg->detnum > 0 && cfg->detdir != NULL && cfg->srcdata == NULL) {
        int Ns = (cfg->srcnum > 0) ? cfg->srcnum : 1;
        int Nd = cfg->detnum;
        cfg->extrasrclen = Ns + Nd;
        cfg->srcdata = (ExtraSrc*)calloc(cfg->extrasrclen, sizeof(ExtraSrc));

        for (int is = 0; is < Ns; is++) {
            cfg->srcdata[is].srcpos.x  = cfg->srcpos.x;
            cfg->srcdata[is].srcpos.y  = cfg->srcpos.y;
            cfg->srcdata[is].srcpos.z  = cfg->srcpos.z;
            cfg->srcdata[is].srcpos.w  = 1.f;  /* every slot launches weight-1 photons, as in mmclab/pmmc and mcx */
            cfg->srcdata[is].srcdir.x  = cfg->srcdir.x;
            cfg->srcdata[is].srcdir.y  = cfg->srcdir.y;
            cfg->srcdata[is].srcdir.z  = cfg->srcdir.z;
            cfg->srcdata[is].srcdir.w  = cfg->srcdir.w;  /* keep the focal length, isotropic (nan) or Lambertian (-inf) launch, as mmclab/pmmc */
            cfg->srcdata[is].srcparam1 = cfg->srcparam1;
            cfg->srcdata[is].srcparam2 = cfg->srcparam2;
        }

        for (int id = 0; id < Nd; id++) {
            cfg->srcdata[Ns + id].srcpos.x    = cfg->detpos[id].x;
            cfg->srcdata[Ns + id].srcpos.y    = cfg->detpos[id].y;
            cfg->srcdata[Ns + id].srcpos.z    = cfg->detpos[id].z;
            cfg->srcdata[Ns + id].srcpos.w    = 1.f;
            cfg->srcdata[Ns + id].srcdir.x    = cfg->detdir[id].x;
            cfg->srcdata[Ns + id].srcdir.y    = cfg->detdir[id].y;
            cfg->srcdata[Ns + id].srcdir.z    = cfg->detdir[id].z;
            cfg->srcdata[Ns + id].srcdir.w    = cfg->detdir[id].w;
            cfg->srcdata[Ns + id].srcparam1.x = cfg->detpos[id].w; /* detector radius (disk source) */
            cfg->srcdata[Ns + id].srcparam1.y = 0.f;
            cfg->srcdata[Ns + id].srcparam1.z = 0.f;
            cfg->srcdata[Ns + id].srcparam1.w = 0.f;
        }

        if (MCX_IS_ADJOINT_TYPE(cfg->outputtype)) {
            cfg->srcid = -1;
        }
    }

    /* the Jacobian channels (Optode.SDMap/cfg.sdmap) index the forward sources and the detectors */
    if (cfg->sdmap && MCX_IS_ADJOINT_TYPE(cfg->outputtype) && cfg->extrasrclen > cfg->detnum) {
        unsigned int Ns = (unsigned int)(cfg->extrasrclen - cfg->detnum);

        for (unsigned int i = 0; i < cfg->sdmaplen; i++) {
            if (cfg->sdmap[i << 1] >= Ns || cfg->sdmap[(i << 1) + 1] >= (unsigned int)cfg->detnum) {
                MMC_ERROR(-6, "cfg.sdmap/Optode.SDMap contains a source or detector index out of range (both start from 1)");
            }
        }
    }
}

/**
 * @brief Return the number of adjoint Jacobian channels
 *
 * the rows of cfg.sdmap/Optode.SDMap if given, otherwise every source/detector pair (Ns*Nd);
 * only valid after the detectors are appended as adjoint sources
 * @param[in] cfg: simulation configuration
 */

unsigned int mcx_jacchannels(mcconfig* cfg) {
    return (cfg->sdmap) ? cfg->sdmaplen : (unsigned int)((cfg->extrasrclen - cfg->detnum) * cfg->detnum);
}

/**
 * @brief Return the 0-based (source, detector) pair of each adjoint Jacobian channel
 *
 * a copy of cfg.sdmap if given, otherwise all pairs with the detector index varying the fastest;
 * the caller frees the returned buffer of 2*mcx_jacchannels(cfg) values
 * @param[in] cfg: simulation configuration
 */

unsigned int* mcx_getsdmap(mcconfig* cfg) {
    unsigned int nch = mcx_jacchannels(cfg), Nd = (unsigned int)cfg->detnum;
    unsigned int* sdmap = (unsigned int*)malloc(sizeof(unsigned int) * 2 * (nch > 0 ? nch : 1));

    for (unsigned int i = 0; i < nch; i++) {
        sdmap[i << 1]       = (cfg->sdmap) ? cfg->sdmap[i << 1] : i / Nd;
        sdmap[(i << 1) + 1] = (cfg->sdmap) ? cfg->sdmap[(i << 1) + 1] : i % Nd;
    }

    return sdmap;
}

#ifndef MCX_CONTAINER

/**
 * @brief Main function to read user command line options
 *
 * This function process user command line inputs and parse all short and long options.
 *
 * @param[in] argc: the number of total command line parameters
 * @param[in] argv: the pointer to all command line options
 * @param[in] cfg: simulation configuration
 */

void mcx_parsecmd(int argc, char* argv[], mcconfig* cfg) {
    int i = 1, isinteractive = 1;
    char issavelog = -1;  /* -l: 1 the log in <session>.log, 0 no banner; a bare -l is 1 */
    char filename[MAX_PATH_LENGTH] = {0}, *jsoninput = NULL;
    char logfile[MAX_PATH_LENGTH] = {0};
    float np = 0.f;

#if defined(_WIN32) && defined(USE_OS_TIMER) && !defined(MCX_CONTAINER)
    EnableVTMode();
#endif

    if (argc <= 1) {
        mcx_usage(argv[0], cfg);
        exit(0);
    }

    while (i < argc) {
        if (argv[i][0] == '-') {
            if (argv[i][1] == '-') {
                if (mcx_remap(argv[i])) {
                    MMC_FPRINTF(cfg->flog, "option: %s\n", argv[i]);
                    MMC_ERROR(-2, "unsupported verbose option");
                }
            }

            if (argv[i][1] <= 'z' && argv[i][1] >= 'A') {
                flagset[(int)(argv[i][1])] = 1;
            }

            switch (argv[i][1]) {
                case 'h':
                    mcx_usage(argv[0], cfg);
                    exit(0);

                case 'i':
                    if (filename[0]) {
                        MMC_ERROR(-2, "you can not specify both interactive mode and config file");
                    }

                    isinteractive = 1;
                    break;

                case 'f':
                    isinteractive = 0;

                    if (i < argc - 1 && argv[i + 1][0] == '{') {
                        jsoninput = argv[i + 1];
                        i++;
                    } else if (i == argc - 1 || argv[i + 1][0] == '-') {
                        runcommand("", "", &jsoninput);
                        isinteractive = 2;
                        i += (i < argc - 1);
                    } else {
                        i = mcx_readstrarg(argc, argv, i, filename, sizeof(filename));
                    }

                    break;

                case 'n':
                    i = mcx_readarg(argc, argv, i, &np, "float");
                    cfg->nphoton = (size_t)np;
                    break;

                case 't':
                    i = mcx_readarg(argc, argv, i, &(cfg->nthread), "int");
                    break;

                case 'T':
                    i = mcx_readarg(argc, argv, i, &(cfg->nblocksize), "int");
                    break;

                case 's':
                    i = mcx_readstrarg(argc, argv, i, cfg->session, sizeof(cfg->session));
                    break;

                case 'q':
                    i = mcx_readarg(argc, argv, i, &(cfg->issaveseed), "bool");
                    break;

                case 'g':
                    i = mcx_readarg(argc, argv, i, &(cfg->maxgate), "int");
                    break;

                case 'b':
                    i = mcx_readarg(argc, argv, i, &(cfg->isreflect), "bool");
                    break;

                case 'd':
                    i = mcx_readarg(argc, argv, i, &(cfg->issavedet), "bool");
                    break;

                case 'm':
                    i = mcx_readarg(argc, argv, i, &(cfg->mcmethod), "int");
                    break;

                case 'x':
                    i = mcx_readarg(argc, argv, i, &(cfg->issaveexit), "bool");

                    if (cfg->issaveexit) {
                        cfg->issavedet = 1;
                    }

                    break;

                case 'X':
                    i = mcx_readarg(argc, argv, i, &(cfg->issaveref), "char");

                    if (cfg->issaveref) {
                        cfg->issaveref = 1;
                    }

                    break;

                case 'Z':
                    if (i + 1 < argc && isalpha((int)(argv[i + 1][0])) ) {
                        cfg->zipid = mcx_keylookup(argv[++i], zipformat);
                    } else {
                        i = mcx_readarg(argc, argv, i, &(cfg->zipid), "int");
                    }

                    {
                        /* an index into zipformat[]: an unknown name is -1, and a
                           number was used unchecked */
                        int nzip = 0;

                        while (zipformat[nzip][0] != '\0') {
                            nzip++;
                        }

                        if (cfg->zipid < 0 || cfg->zipid >= nzip) {
                            MMC_ERROR(-1, "unsupported compression method given to -Z/--zip");
                        }

                        if (!mcx_hascodec(zipformat[cfg->zipid])) {
                            MMC_ERROR(-1, "this mmc does not include the compression method given to -Z/--zip (lzip and lzma are not built in)");
                        }
                    }

                    break;

                case 'C':
                    i = mcx_readarg(argc, argv, i, &(cfg->basisorder), "bool");
                    break;

                case 'V':
                    i = mcx_readarg(argc, argv, i, &(cfg->isspecular), "bool");
                    break;

                case 'v':
                    mcx_version(cfg);
                    break;

                case 'r':
                    i = mcx_readarg(argc, argv, i, &(cfg->respin), "int");
                    break;

                case 'S':
                    i = mcx_readarg(argc, argv, i, &(cfg->issave2pt), "bool");
                    break;

                case 'e':
                    i = mcx_readarg(argc, argv, i, &(cfg->minenergy), "float");
                    break;

                case 'U':
                    i = mcx_readarg(argc, argv, i, &(cfg->isnormalized), "bool");
                    break;

                case 'E':
                    if (i + 1 < argc && strstr(argv[i + 1], ".mch") != NULL) { /*give an mch file to initialize the seed*/
#if defined(MMC_LOGISTIC) || defined(MMC_SFMT)
                        MMC_ERROR(-1, "seeding file is not supported in this binary");
#else
                        i = mcx_readstrarg(argc, argv, i, cfg->seedfile, sizeof(cfg->seedfile));
                        cfg->seed = SEED_FROM_FILE;
#endif
                    } else {
                        i = mcx_readarg(argc, argv, i, &(cfg->seed), "int");
                    }

                    break;

                case 'F':
                    if (i + 1 >= argc) {
                        MMC_ERROR(-1, "incomplete input");
                    }

                    if ((cfg->outputformat = mcx_keylookup(argv[++i], outputformat)) < 0) {
                        MMC_ERROR(-2, "the specified output data type is not recognized");
                    }

                    break;

                case 'O':
                    i = mcx_readarg(argc, argv, i, &(cfg->outputtype), "char");

                    if (mcx_lookupindex(&(cfg->outputtype), outputtype)) {
                        MMC_ERROR(-2, "the specified output data type is not recognized");
                    }

                    break;

                case 'M':
                    i = mcx_readarg(argc, argv, i, &(cfg->method), "char");

                    if (mcx_lookupindex(&(cfg->method), raytracing)) {
                        MMC_ERROR(-2, "the specified ray-tracing method is not recognized");
                    }

                    break;

                case 'R':
                    i = mcx_readarg(argc, argv, i, &(cfg->sradius), "float");
                    break;

                case 'P':
                    i = mcx_readarg(argc, argv, i, &(cfg->replaydet), "int");
                    break;

                case 'u':
                    i = mcx_readarg(argc, argv, i, &(cfg->unitinmm), "float");
                    break;

                case 'l':
                    if (i + 1 < argc && mcx_isnulllog(argv[i + 1])) { /* -l none: silence the log */
                        issavelog = -2;
                        i++;
                        break;
                    }

                    i = mcx_readarg(argc, argv, i, &issavelog, "bool");
                    break;

                case 'L':
                    cfg->isgpuinfo = 2;
                    break;

                case 'I':
                    cfg->isgpuinfo = 1;
                    break;

                case 'J':
                    cfg->compileropt[strlen(cfg->compileropt)] = ' ';
                    i = mcx_readstrarg(argc, argv, i, cfg->compileropt + strlen(cfg->compileropt), sizeof(cfg->compileropt) - strlen(cfg->compileropt));
                    break;

                case 'o':
                    i = mcx_readarg(argc, argv, i, &(cfg->optlevel), "int");
                    break;

                case 'D':
                    if (i + 1 < argc && isalpha((int)argv[i + 1][0]) ) {
                        cfg->debuglevel = mcx_parsedebugopt(argv[++i], debugflag);
                    } else {
                        i = mcx_readarg(argc, argv, i, &(cfg->debuglevel), "int");
                    }

                    break;

                case 'k':
                    i = mcx_readarg(argc, argv, i, &(cfg->voidtime), "int");
                    break;

                case 'H':
                    i = mcx_readarg(argc, argv, i, &(cfg->maxdetphoton), "int");
                    break;

                case 'A':
                    i = mcx_readarg(argc, argv, i, &(cfg->autopilot), "bool");
                    break;

                case 'c':
                    if (i + 1 < argc && isalpha((int)argv[i + 1][0]) ) {
                        cfg->compute = mcx_keylookup(argv[++i], computebackend);
                    } else {
                        i = mcx_readarg(argc, argv, i, &(cfg->compute), "int");
                    }

                    if (cfg->compute < 0) {
                        MMC_ERROR(-2, "the specified compute backend is not supported");
                    }

                    break;

                case 'G':

                    /* a 0/1 mask or a device name pattern ("4070", "titan:2"), else a device number */
                    if (i + 1 < argc && (mcx_isbinstr(argv[i + 1]) || !mcx_isdeviceindex(argv[i + 1]))) {
                        i = mcx_readstrarg(argc, argv, i, cfg->deviceid, sizeof(cfg->deviceid));
                        break;
                    } else {
                        i = mcx_readarg(argc, argv, i, &(cfg->gpuid), "int");
                        memset(cfg->deviceid, '0', MAX_DEVICE);

                        if (cfg->gpuid > 0 && cfg->gpuid < MAX_DEVICE) {
                            cfg->deviceid[cfg->gpuid - 1] = '1';
                        }

                        break;
                    }

                case 'W':
                    i = mcx_readarg(argc, argv, i, cfg->workload, "floatlist");
                    break;

                case 'j':
                    if (i + 1 < argc) {
                        int len = strlen(argv[i + 1]);

                        if (cfg->extrajson) {
                            free(cfg->extrajson);
                        }

                        cfg->extrajson = (char*)calloc(1, len + 1);
                        memcpy(cfg->extrajson, argv[++i], len);
                    } else {
                        MMC_ERROR(-1, "json fragment is expected after --json");
                    }

                    break;

                case 'Q':
                    if (i + 1 < argc && isalpha((int)(argv[i + 1][0])) ) {
                        int idx = mcx_keylookup(argv[++i], benchname);

                        if (idx == -1) {
                            MMC_ERROR(-1, "Unsupported bechmark.");
                        }

                        isinteractive = 0;
                        jsoninput = (char*)benchjson[idx];
                    } else {
                        MMC_FPRINTF(cfg->flog, "Built-in benchmarks:\n");

                        for (i = 0; i < sizeof(benchname) / sizeof(char*) - 1; i++) {
                            MMC_FPRINTF(cfg->flog, "\t%s\n", benchname[i]);
                        }

                        exit(0);
                    }

                    break;

                case 'N':
                    if (i == argc - 1 || argv[i + 1][0] == '-' || argv[i + 1][0] == '{' || strchr(argv[i + 1], '=')) {
                        char* jbuf = NULL;

                        if (i < argc - 1 && argv[i + 1][0] == '{') {
                            char cmd[MAX_PATH_LENGTH] = "curl -s -X POST -H 'Content-Type: application/json' -d ";
                            sprintf(cmd + strlen(cmd), "'%s' \"https://neurojson.io:7777/mmc/_find\"", argv[i + 1]);
                            runcommand(cmd, "", &jbuf);
                        } else if (i < argc - 1 && strchr(argv[i + 1], '=')) {
                            char cmd[MAX_PATH_LENGTH] = "curl -s -X GET 'https://neurojson.io:7777/mmc/_all_docs?";
                            sprintf(cmd + strlen(cmd), "%s'", argv[i + 1]);
                            runcommand(cmd, "", &jbuf);
                        } else {
                            runcommand("curl -s -X POST -H 'Content-Type: application/json' -d '{\"selector\": {\"Session\": {\"$gt\": null}},\"fields\": [\"_id\"],\"limit\":50}' \"https://neurojson.io:7777/mmc/_find\"", "", &jbuf);
                        }

                        mcx_printnetlist(jbuf);
                        free(jbuf);
                        exit(0);
                    } else {
                        if (strstr(argv[i + 1], "http") == argv[i + 1]) {
                            runcommand("curl -s -X GET ", argv[i + 1], &jsoninput);
                        } else if (strchr(argv[i + 1], '/')) {
                            runcommand("curl -s -X GET https://neurojson.io:7777/", argv[i + 1], &jsoninput);
                        } else {
                            runcommand("curl -s -X GET https://neurojson.io:7777/mmc/", argv[i + 1], &jsoninput);
                        }

                        isinteractive = 2;
                    }

                    break;

                case '-':  /*additional verbose parameters*/
                    if (strcmp(argv[i] + 2, "momentum") == 0) {
                        i = mcx_readarg(argc, argv, i, &(cfg->ismomentum), "bool");

                        if (cfg->ismomentum) {
                            cfg->issavedet = 1;
                        }
                    } else if (strcmp(argv[i] + 2, "atomic") == 0) {
                        char isatomic = 1;
                        i = mcx_readarg(argc, argv, i, &isatomic, "bool");

                        if (!isatomic) {
                            MMC_FPRINTF(cfg->flog, S_RED "WARNING: --atomic 0 is deprecated and ignored; non-atomic accumulation raced and lost part of the deposited energy, at no speed benefit\n" S_RESET);
                        }
                    } else if (strcmp(argv[i] + 2, "root") == 0) {
                        i = mcx_readstrarg(argc, argv, i, cfg->rootpath, sizeof(cfg->rootpath));
                    } else if (strcmp(argv[i] + 2, "dumpjson") == 0) {
                        cfg->jsonfile[0] = '-';

                        /* --dumpjson followed by nothing or another option prints to stdout, by a number
                           selects the dump mode, and by anything else (including an absolute or ./ path,
                           which used to be read as a number and silently ignored) names the output file */
                        if (i + 1 >= argc || (argv[i + 1][0] == '-' && argv[i + 1][1] != '\0')) {
                            cfg->isdumpjson = 1;
                        } else if (!isdigit((int)(argv[i + 1][0]))) {
                            cfg->isdumpjson = 1;
                            snprintf(cfg->jsonfile, sizeof(cfg->jsonfile), "%s", argv[i + 1]); /* memcpy of MAX_PATH_LENGTH left no terminator */
                            i++;
                        } else {
                            i = mcx_readarg(argc, argv, i, &(cfg->isdumpjson), "bool");
                        }
                    } else if (strcmp(argv[i] + 2, "debugphoton") == 0) {
                        i = mcx_readarg(argc, argv, i, &(cfg->debugphoton), "int");
                    } else if (strcmp(argv[i] + 2, "kernel") == 0) {
                        i = mcx_readstrarg(argc, argv, i, cfg->kernelfile, sizeof(cfg->kernelfile));
                    } else if (strcmp(argv[i] + 2, "maxjumpdebug") == 0) {
                        i = mcx_readarg(argc, argv, i, &(cfg->maxjumpdebug), "int");
                    } else if (strcmp(argv[i] + 2, "jdata") == 0) {
                        if (i + 1 >= argc || mcx_parsejdataopt(argv[++i], cfg)) {
                            MMC_ERROR(-1, "--jdata needs key=value settings: level, thread, chunk, index, const, shuffle, min, align");
                        }
                    } else if (strcmp(argv[i] + 2, "gridsize") == 0) {
                        i = mcx_readarg(argc, argv, i, &(cfg->steps.x), "float");
                        cfg->steps.y = cfg->steps.x;
                        cfg->steps.z = cfg->steps.x;
                    } else if (strcmp(argv[i] + 2, "srcid") == 0) {
                        i = mcx_readarg(argc, argv, i, &(cfg->srcid), "int");
                    } else {
                        MMC_FPRINTF(cfg->flog, "unknown verbose option: --%s\n", argv[i] + 2);
                    }

                    break;

                default: {
                    MMC_FPRINTF(cfg->flog, "option: %s\n", argv[i]);
                    MMC_ERROR(-1, "unsupported command line option");
                }
            }
        }

        i++;
    }

    if (issavelog == 0) {
        cfg->printnum = -1;
    }

    if (issavelog == -2) { /* -l none (or NUL, /dev/null): nothing is printed, not even the progress bar */
#ifdef _WIN32
        cfg->flog = fopen("NUL", "wt");
#else
        cfg->flog = fopen("/dev/null", "wt");
#endif

        if (cfg->flog == NULL) {
            cfg->flog = stdout;
        }

        mcx_lognull = 1;
    }

    if (issavelog > 0) {
        sprintf(logfile, "%s.log", (cfg->session[0] ? cfg->session : "unnamed"));
        cfg->flog = fopen(logfile, "wt");

        if (cfg->flog == NULL) {
            cfg->flog = stdout;
            MMC_FPRINTF(cfg->flog, "unable to save to log file, will print from stdout\n");
        }
    }

    if (cfg->kernelfile[0] != '\0' && cfg->isgpuinfo != 2) {
        FILE* fp = fopen(cfg->kernelfile, "rb");
        int srclen;

        if (fp == NULL) {
            mcx_error(-10, "the specified OpenCL kernel file does not exist!", __FILE__, __LINE__);
        }

        fseek(fp, 0, SEEK_END);
        srclen = ftell(fp);

        if (cfg->clsource != (char*)mmc_core_cl) {
            free(cfg->clsource);
        }

        cfg->clsource = (char*)malloc(srclen + 1);
        fseek(fp, 0, SEEK_SET);
        MMC_ASSERT((fread(cfg->clsource, srclen, 1, fp) == 1));
        cfg->clsource[srclen] = '\0';
        fclose(fp);
    }

    if ((cfg->outputtype == otJacobian || cfg->outputtype == otWL || cfg->outputtype == otWP) && cfg->seed != SEED_FROM_FILE) {
        MMC_ERROR(-1, "Jacobian output is only valid in the replay mode. Please give an mch file after '-E'.");
    }

    if (MCX_IS_ADJOINT_TYPE(cfg->outputtype) && cfg->seed == SEED_FROM_FILE) {
        MMC_ERROR(-1, "Adjoint Jacobian output is not valid in replay mode.");
    }

    if (MCX_IS_ADJOINT_TYPE(cfg->outputtype) && cfg->method != rtBLBadouelGrid && cfg->basisorder != 1) {
        MMC_ERROR(-1, "Mesh-mode adjoint Jacobian requires basisorder=1 (nodal fluence); "
                  "use -M G for grid output or set --basisorder 1.");
    }

    if (cfg->isgpuinfo != 2) { /*print gpu info only*/
        if (isinteractive == 2 && jsoninput) {
            mcx_loadfromjson(jsoninput, cfg);
            free(jsoninput);
        } else if (isinteractive) {
            mcx_readconfig("", cfg);
        } else if (jsoninput) {
            mcx_loadfromjson(jsoninput, cfg);
        } else {
            mcx_readconfig(filename, cfg);
        }

        if (cfg->extrajson) {
            void* jroot = mcx_jsonparse(cfg->extrajson);

            if (jroot) {
                cfg->extrajson[0] = '_';
                mcx_loadjson(jroot, cfg);
                mcx_jsonfree(jroot);
            } else {
                MMC_ERROR(-1, "invalid json fragment following --json");
            }
        }
    }

    if (cfg->isgpuinfo == 0) {
        mcx_validatecfg(cfg);
    }
}

void mcx_savedetphoton(float* ppath, void* seeds, int count, int doappend, mcconfig* cfg) {
    FILE* fp;
    char fhistory[MAX_FULL_PATH];

    if (cfg->outputformat == ofJNifti) {
        mcx_savejdet(ppath, seeds, count, doappend, cfg);
        return;
    }

    if (cfg->outputformat == ofBJNifti) {
        mcx_savejdb(ppath, seeds, count, doappend, cfg);
        return;
    }

    /* his.detected is 0 for trajectory data, which is saved in .mct, not over the .mch file */
    char filetag = ((cfg->his.detected == 0 && cfg->his.savedphoton) ? 't' : 'h');

    if (cfg->rootpath[0]) {
        sprintf(fhistory, "%s%c%s.mc%c", cfg->rootpath, pathsep, cfg->session, filetag);
    } else {
        sprintf(fhistory, "%s.mc%c", cfg->session, filetag);
    }

    if (doappend) {
        fp = fopen(fhistory, "ab");
    } else {
        fp = fopen(fhistory, "wb");
    }

    if (fp == NULL) {
        mcx_error(-2, "can not save data to disk", __FILE__, __LINE__);
    }

    fwrite(&(cfg->his), sizeof(history), 1, fp);
    fwrite(ppath, sizeof(float), count * cfg->his.colcount, fp);

    if (cfg->issaveseed && seeds != NULL && cfg->his.seedbyte) { /* the seeds that -E file.mch replays */
        fwrite(seeds, cfg->his.seedbyte, count, fp);
    }

    fclose(fp);
}

#endif

/**
 * @brief Print MCX software version
 *
 * @param[in] cfg: simulation configuration
 */

void mcx_version(mcconfig* cfg) {
    const char ver[] = "$Rev::      $ " MMC_VERSION;
    unsigned int v = 0;
    sscanf(ver, "$Rev::%x", &v);
    MMC_FPRINTF(stdout, "MMC Revision:\t%x\nVersion:\t%s\nMajor:\t\t%d\nMinor:\t\t%d\n", v, MMC_VERSION, MMC_VERSION_MAJOR, MMC_VERSION_MINOR);
    exit(0);
}

/**
 * @brief Print MCX output header
 *
 * @param[in] cfg: simulation configuration
 */

void mcx_printheader(mcconfig* cfg) {
    if (cfg->printnum < 0) {  /* flog=0 (mcxlab, pmcx): the log without the banner */
        return;
    }

    MMC_FPRINTF(cfg->flog, S_YELLOW "\
###############################################################################\n\
#                     Mesh-based Monte Carlo (MMC) - OpenCL                   #\n\
#          Copyright (c) 2010-2026 Qianqian Fang <q.fang at neu.edu>          #\n\
#" S_BLUE "              https://mcx.space/#mmc  &  https://neurojson.io                " S_YELLOW "#\n\
#                                                                             #\n\
#Computational Optics & Translational Imaging (COTI) Lab [https://fanglab.org]#\n\
#   Department of Bioengineering, Northeastern University, Boston, MA, USA    #\n\
###############################################################################\n\
#    The MCX Project is funded by the NIH/NIGMS under grant R01-GM114365      #\n\
###############################################################################\n\
#  Open-source codes and reusable scientific data are essential for research, #\n\
# MCX proudly developed human-readable JSON-based data formats for easy reuse.#\n\
#                                                                             #\n\
#Please visit our free scientific data sharing portal at " S_BLUE "https://neurojson.io " S_YELLOW "#\n\
# and consider sharing your public datasets in standardized JSON/JData format #\n\
###############################################################################\n\
$Rev::      $ " S_GREEN MMC_VERSION S_YELLOW " $Date::                       $ by $Author::             $\n\
###############################################################################\n"S_RESET);
}

/**
 * @brief Print MCX help information
 *
 * @param[in] exename: path and name of the mcx executable
 */

void mcx_usage(char* exename, mcconfig* cfg) {
    mcx_printheader(cfg);
    printf("\n\
usage: %s <param1> <param2> ...\n\
where possible parameters include (the first item in [] is the default value)\n\
\n"S_BOLD S_CYAN"\
== Required option ==\n"S_RESET"\
 -f config     (--input)       read an input file in the .json format,if config\n\
                               string starts with '{',it is parsed as an inline\n\
                               JSON input file; if -f is followed by nothing or\n\
                               a single '-', it reads input from stdin via pipe\n\
 -Q benchmark  (--bench)       run a built-in benchmark, -Q only to list\n\
 -N benchmark  (--net)         get benchmark from NeuroJSON.io, -N only to list\n\
                               benchmark can be dataset URL,or dbname/benchname\n\
                               requires 'curl', install from https://curl.se/\n\
\n"S_BOLD S_CYAN"\
== MC options ==\n"S_RESET"\
 -n [0.|float] (--photon)      total photon number, max allowed value is 2^32-1\n\
 -b [0|1]      (--reflect)     1 do reflection at int&ext boundaries, 0 no ref.\n\
 -U [1|0]      (--normalize)   1 to normalize the fluence to unitary,0 save raw\n\
 -m [0|1]      (--mc)          0 use MCX-styled MC method, 1 use MCML style MC\n\
 -C [1|0]      (--basisorder)  1 piece-wise-linear basis for fluence,0 constant\n\
 -u [1.|float] (--unitinmm)    define the mesh data length unit in mm\n\
 -E [1648335518|int|mch](--seed) set random-number-generator seed;\n\
                               if an mch file is followed, MMC \"replays\" \n\
                               the detected photons; the replay mode can be used\n\
                               to calculate the mua/mus Jacobian matrices\n\
 -P [0|int]    (--replaydet)   replay only the detected photons from a given \n\
                               detector (det ID starts from 1), use with -E \n\
 -M [%c|SG]    (--method)      choose ray-tracing algorithm (only use 1 letter)\n\
                               P - Plucker-coordinate ray-tracing algorithm\n\
                               H - Havel's SSE4 ray-tracing algorithm\n\
                               B - partial Badouel's method (used by TIM-OS)\n\
                               S - branch-less Badouel's method with SSE\n\
                               G - dual-grid MMC (DMMC) with voxel data output\n\
 -e [1e-6|float](--minenergy)  minimum energy level to trigger Russian roulette\n\
 -V [0|1]      (--specular)    1 source located in the background,0 inside mesh\n\
 -k [1|0]      (--voidtime)    when src is outside, 1 enables timer inside void\n\
\n"S_BOLD S_CYAN"\
== GPU options ==\n"S_RESET"\
 -A [1|int]    (--autopilot)   auto thread config:1 enable;0 disable\n\
                               1 also dispatches photons dynamically (GPU and\n\
                               CPU threads), so runs with the same seed agree\n\
                               statistically but not bit-wise; 2 picks the\n\
                               sizes as 1 does but splits photons statically,\n\
                               so a run is reproduced on the same device and\n\
                               thread count; 0 also uses strict math (OpenCL)\n\
 -c [opencl,sse,cuda](--compute) select compute backend (default to opencl)\n\
                               can also use 0: sse, 1: opencl, 2: cuda\n\
 -G [0|int]    (--gpu)         specify which GPU to use, list GPU by -L; 0 auto\n\
      or                       if set to -1, CPU-based SSE mmc will be used\n\
 -G '1101'     (--gpu)         using multiple devices (1 enable, 0 disable)\n\
      or\n\
 -G 'name:N'   (--gpu)         the N-th device (':N' omitted: the first) whose\n\
                               name contains 'name', ignoring case, e.g.\n\
                               -G 4070, -G titan:2; -L lists the device names\n\
 -W '50,30,20' (--workload)    workload for active devices; normalized by sum\n\
 --atomic [1|0]                deprecated and ignored; atomic accumulation is\n\
                               always used, non-atomic mode raced and lost data\n\
 --kernel my_simu.cl           user specified OpenCL kernel source file\n\
\n"S_BOLD S_CYAN"\
== Output options ==\n"S_RESET"\
 -s sessionid  (--session)     a string used to tag all output file names\n\
 -O [X|XFEJLP...] (--outputtype) X - output flux, F - fluence, E - energy density\n\
                               J - Jacobian, L - weighted path length, P -\n\
                               weighted scattering count (J,L,P: replay mode)\n\
                               R - RF forward (complex fluence, set omega)\n\
                               A - adjoint mua Jacobian (grid mode, set detdir)\n\
                               D - adjoint D-coefficient Jacobian\n\
                               U - adjoint mus Jacobian, V - adjoint musp Jacobian\n\
                               W - dual adjoint [J_mua, J_D]\n\
                               Q - dual adjoint [J_mua, J_musp']\n\
 -d [0|1]      (--savedet)     1 to save photon info at detectors,0 not to save\n\
 -H [1000000] (--maxdetphoton) max number of detected photons\n\
 -S [1|0]      (--save2pt)     1 to save the fluence field, 0 do not save\n\
 -x [0|1]      (--saveexit)    1 to save photon exit positions and directions\n\
                               setting -x to 1 also implies setting '-d' to 1\n\
 -X [0|1]      (--saveref)     save diffuse reflectance/transmittance on the \n\
                               exterior surface. The output is stored in a \n\
                               file named *_dref.dat, and the 2nd column of \n\
                               the data is resized to [#Nf, #time_gate] where\n\
                               #Nf is the number of triangles on the surface; \n\
                               #time_gate is the number of total time gates. \n\
                               To plot the surface diffuse reflectance, the \n\
                               output triangle surface mesh can be extracted\n\
                               by faces=faceneighbors(cfg.elem,'rowmajor');\n\
                               where 'faceneighbors' is part of Iso2Mesh.\n\
 -q [0|1]      (--saveseed)    1 save RNG seeds of detected photons for replay\n\
 -F [bin|...] (--outputformat) 'ascii', 'bin' (in 'double'), 'mc2' (double) \n\
                               'hdr' (Analyze) or 'nii' (nifti, double)\n\
                               mc2 - MCX mc2 format (binary 64bit float)\n\
                               jnii - JNIfTI format (https://neurojson.org)\n\
                               bnii - Binary JNIfTI (https://neurojson.org)\n\
                               nii - NIfTI format\n\
                               hdr - Analyze 7.5 hdr/img format\n\
    the bnii/jnii formats support compression (-Z) and generate small files\n\
    load jnii (JSON) and bnii (UBJSON) files using below lightweight libs:\n\
      MATLAB/Octave: JNIfTI toolbox   https://github.com/NeuroJSON/jnifti, \n\
      MATLAB/Octave: JSONLab toolbox  https://github.com/fangq/jsonlab, \n\
      Python:        PyJData:         https://pypi.org/project/jdata\n\
      JavaScript:    JSData:          https://github.com/NeuroJSON/jsdata\n\
 -Z [zlib|...] (--zip)      set compression method if -F jnii/bnii or --dumpjson\n\
                            is used (when saving data to JSON/JNIfTI format)\n\
                            0 zlib: zip format (moderate compression,fast) \n\
                            1 gzip: gzip format (compatible with *.gz)\n\
                            2 base64: no compression (base64 text in JSON,\n\
                              typed binary in BJData)\n\
                            5 lz4: LZ4 format (low compression,extrem. fast)\n\
                            6 lz4hc: LZ4HC format (moderate compression,fast)\n\
                            (3 lzip and 4 lzma are not built into this mmc)\n\
 --jdata 'key=val,...'      JData encoding of saved arrays (with -Z); keys:\n\
                            level=0-9  compression level (0: the default)\n\
                            thread=N   threads (0: all cores, at most 8)\n\
                            chunk=0|auto|NxNxN  tiles of a saved volume\n\
                                       (0: one compressed payload, default)\n\
                            index=0|1  save the tile offsets (bnii only)\n\
                            const=0|1  store tiles of one value as a number\n\
                            shuffle=0|-1|N byte-shuffle before compressing\n\
                            min=N      compress arrays of more than N elements\n\
                            align=N    bnii: uncompressed arrays at N bytes\n\
 --dumpjson [-,2,'file.json'] export all settings, including volume data using\n\
                          JSON/JData (https://neurojson.org) format for \n\
                          easy sharing; can be reused using -f\n\
                          if followed by nothing or '-', mmc will print\n\
                          the JSON to the console; write to a file if file\n\
                          name is specified; by default, prints settings\n\
                          after pre-processing; '--dumpjson 2' prints \n\
                          raw inputs before pre-processing\n\
\n"S_BOLD S_CYAN"\
== User IO options ==\n"S_RESET"\
 -h            (--help)        print this message\n\
 -v            (--version)     print MMC version information\n\
 -l [1|0|none] (--log)         1 or no value: messages to <session>.log;\n\
                               0: print them on the screen without the banner;\n\
                               none: print nothing, not even the progress bar\n\
 -i            (--interactive) interactive mode\n\
\n"S_BOLD S_CYAN"\
== Debug options ==\n"S_RESET"\
 -D [0|int]    (--debug)       print debug information (you can use an integer\n\
  or                           or a string by combining the following flags)\n\
 -D [''|SCBWDIOXATRPEM]        1 S  photon movement info\n\
                               2 C  print ray-polygon testing details\n\
                               4 B  print Bary-centric coordinates\n\
                               8 W  print photon weight changes\n\
                              16 D  print distances\n\
                              32 I  entering a triangle\n\
                              64 O  exiting a triangle\n\
                             128 X  hitting an edge\n\
                             256 A  accumulating weights to the mesh\n\
                             512 T  timing information\n\
                            1024 R  debugging reflection\n\
                            2048 P  show progress bar\n\
                            4096 E  exit photon info\n\
                            8192 M  return photon trajectories\n\
      combine multiple items by using a string, or add selected numbers together\n\
 --debugphoton [-1|int]        to print the debug info specified by -D only for\n\
                               a single photon, followed by its index (1-based)\n\
\n"S_BOLD S_CYAN"\
== Additional options ==\n"S_RESET"\
 --momentum     [0|1]          1 to save photon momentum transfer,0 not to save\n\
 --gridsize     [1|float]      if -M G is used, this sets the grid size in mm\n\
 --srcid  [0|-1,0,1,2,..]      -1 simulate each source/detector slot separately\n\
                               0 all sources together (default)\n\
                               -2 append detectors as adjoint sources (forward\n\
                               fluence in all Ns+Nd slots, no Jacobian)\n\
                               N>0 run only the N-th source\n\
 --maxjumpdebug [10000000|int] when trajectory is requested (i.e. -D S),\n\
                               use this parameter to set the maximum positions\n\
                               stored (default: 1e7)\n\
\n"S_BOLD S_CYAN"\
== Example ==\n"S_RESET"\
example: (list built-in benchmarks: -Q/--bench)\n"S_CYAN"\
       %s -Q\n" S_RESET"\
or (use multiple devices - 1st,2nd and 4th GPUs - together with equal load)\n"S_CYAN"\
       %s -Q dmmc-cube60 -n 1e7 -G 1101 -W 10,10,10\n" S_RESET"\
or (use inline json setting modifier)\n"S_CYAN"\
       %s -f input.json -j '{\"Optode\":{\"Source\":{\"Type\":\"isotropic\"}}}'\n" S_RESET"\
or (dump simulation in a single json file)\n"S_CYAN"\
       %s -Q dmmc-cube60 --dumpjson\n" S_RESET"\
or (use -N/--net to browse community-contributed mmc simulations at https://neurojson.io)\n"S_CYAN"\
       %s -N\n" S_RESET"\
or (run user-shared mmc simulations, see full list at https://neurojson.org/db/mmc)\n"S_CYAN"\
       %s -N dmmc-cube60\n" S_RESET"\
or (use -f - to read piped input file modified by shell text processing utilities)\n"S_CYAN"\
       %s -Q dmmc-cube60 --dumpjson | sed -e 's/pencil/isotropic/g' | %s -f -\n" S_RESET"\
or (download/modify simulations from NeuroJSON.io and run with mmc -f)\n"S_CYAN"\
       curl -s -X GET https://neurojson.io:7777/mmc/dmmc-cube60 | jq '.Forward.Dt = 1e-9' | %s -f\n", exename,
#ifdef USE_OPENCL
           'G',
#else
#ifdef MMC_USE_SSE
           'H',
#else
           'P',
#endif
#endif
           exename, exename, exename, exename, exename, exename, exename, exename, exename);
}
