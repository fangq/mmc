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
\file    mmc_host.c

\brief   << Driver program of MMC >>
*******************************************************************************/

#include <stdlib.h>
#include <string.h>
#include "mmc_host.h"
#include "mmc_tictoc.h"
#include "mmc_const.h"

#ifdef _OPENMP
    #include <omp.h>
#endif

/***************************************************************************//**
In this unit, we first launch a master thread and initialize the
necessary data structures. This include the command line options (cfg),
tetrahedral mesh (mesh) and the ray-tracer precomputed data (tracer).
*******************************************************************************/

#ifndef MCX_CONTAINER


/**
 * \brief Initialize simulation configuration structure cfg using command line options
 *
 * \param[out] cfg: the simulation configuration structure
 * \param[in] mesh: the mesh data structure
 * \param[in] tracer: the ray-tracer data structure
 * \param[in] argc: total number of command line option strings
 * \param[in] argv: command line option string array
 */

int mmc_init_from_cmd(mcconfig* cfg, tetmesh* mesh, raytracer* tracer, int argc, char** argv) {
    mcx_initcfg(cfg);
    mcx_parsecmd(argc, argv, cfg);

    if (cfg->isgpuinfo == 0) {
        mesh_init_from_cfg(mesh, cfg);
    } else {
        mesh_init(mesh);  /* mmc_cleanup frees the mesh, which -L/-I leave unloaded */
    }

    return 0;
}

/**
 * \brief Initialize simulation configuration structure cfg using a JSON input file
 *
 * \param[out] cfg: the simulation configuration structure
 * \param[in] mesh: the mesh data structure
 * \param[in] tracer: the ray-tracer data structure
 * \param[in] jcfg: JSON data structure parsed from the input file
 * \param[in] jmesh: JSON data structure parsed from the mesh data
 */

int mmc_init_from_json(mcconfig* cfg, tetmesh* mesh, raytracer* tracer, char* jcfg, char* jmesh) {
    mcx_initcfg(cfg);
    mcx_loadfromjson(jcfg, cfg);
    mesh_init_from_cfg(mesh, cfg); /*need to define mesh load from json*/
    tracer_init(tracer, mesh, cfg->method);
    return 0;
}

#endif

/**
 * \brief Rest simulation related data structures
 *
 * \param[out] cfg: the simulation configuration structure
 * \param[out] mesh: the mesh data structure
 * \param[out] tracer: the ray-tracer data structure
 */

int mmc_reset(mcconfig* cfg, tetmesh* mesh, raytracer* tracer) {
    mmc_cleanup(cfg, mesh, tracer);
    mcx_initcfg(cfg);
    mesh_init(mesh);
    return 0;
}

/**
 * \brief Clear simulation related data structures
 *
 * \param[out] cfg: the simulation configuration structure
 * \param[out] mesh: the mesh data structure
 * \param[out] tracer: the ray-tracer data structure
 */

int mmc_cleanup(mcconfig* cfg, tetmesh* mesh, raytracer* tracer) {
    tracer_clear(tracer);
    mesh_clear(mesh, cfg);
    mcx_clearcfg(cfg);
    return 0;
}

/**
 * \brief Peprocessing simulation settings and data for simulation
 *
 * \param[out] cfg: the simulation configuration structure
 * \param[out] mesh: the mesh data structure
 * \param[out] tracer: the ray-tracer data structure
 */

int mmc_prep(mcconfig* cfg, tetmesh* mesh, raytracer* tracer) {
    /* Mesh-mode adjoint Jacobian needs nodal fluence (basisorder=1) so that
     * phi(node) is well-defined and ∇φ is non-zero inside each tet. */
    if (MCX_IS_ADJOINT_TYPE(cfg->outputtype) && cfg->method != rtBLBadouelGrid && cfg->basisorder != 1) {
        MMC_ERROR(-4, "mesh-mode adjoint Jacobian requires basisorder=1 (nodal fluence); "
                  "use cfg.method='grid' or set cfg.basisorder=1");
    }

    mcx_prep(cfg);

    /* mcx_prep appends the detectors as adjoint sources in the mmc binary, after mesh_loadelem
       sized the output buffer for the sources alone; resize it for every source/detector slot */
    if (mesh->weight && cfg->extrasrclen > cfg->srcnum) {
        size_t datalen = (cfg->method == rtBLBadouelGrid) ? cfg->crop0.z : ((cfg->basisorder) ? mesh->nn : mesh->ne);
        free(mesh->weight);
        mesh->weight = (double*)calloc(datalen * cfg->maxgate * cfg->extrasrclen, sizeof(double));
    }

    tracer_init(tracer, mesh, cfg->method);
    tracer_prep(tracer, cfg);

    /* Multi-source / adjoint mode: pre-compute per-slot initial element index.
     * Otherwise launchnewphoton would use gcfg->e0 (= source-1's tet) for every
     * slot, corrupting deposits for slots whose launch position isn't inside
     * that single tet. Stashed into srcdata[slot].srcparam2.w and read back by
     * the kernel. Shared across mmclab / pmmc / mmc-binary because all entry
     * points reach this function. */
    mesh_init_srcdata_eid(mesh, cfg);

    /* a source position given without a 4th (weight) element launches photons of
     * weight 1, as the main source does and as in mcx; a 0 weight launched no
     * energy, so the outputs of every slot were divided by 0 */
    if (cfg->srcdata) {
        for (int slot = 0; slot < cfg->extrasrclen; slot++) {
            if (cfg->srcdata[slot].srcpos.w == 0.f) {
                cfg->srcdata[slot].srcpos.w = 1.f;
            }
        }
    }

    /* Precompute <grad(phi_i).grad(phi_j)>*Ve for mesh-mode adjoint Jacobian.
     * Required for J_D in elem/node-based mesh adjoint outputs (mcx-style
     * grid adjoint uses finite differences instead and does not need this). */
    if (MCX_IS_ADJOINT_TYPE(cfg->outputtype) && cfg->method != rtBLBadouelGrid
            && mesh->ne > 0 && mesh->node && mesh->elem && mesh->evol && mesh->deldotdel == NULL) {
        mesh_deldotdel(mesh);
    }

    return 0;
}

/** the arguments of one photon of mmc_run_mp, run through mmc_task_guard by the MATLAB/Python modules */
typedef struct {
    size_t id;
    raytracer* tracer;
    tetmesh* mesh;
    mcconfig* cfg;
    RandType* ran;
    RandType* ran0;
    visitor* visit;
} photontask;

#ifdef USE_FIXEDPOINT
/**
 * \brief Convert the 64-bit fixed-point sums that mesh_accum() stores in a double array to doubles, in place
 */
static void mesh_fixedtodouble(double* buf, size_t len, double scale) {
    size_t i;
    long long q;

    for (i = 0; i < len; i++) {
        memcpy(&q, buf + i, sizeof(q));
        buf[i] = q / scale;
    }
}
#endif

static void mmc_run_photon(void* arg) {
    photontask* t = (photontask*)arg;
    onephoton(t->id, t->tracer, t->mesh, t->cfg, t->ran, t->ran0, t->visit);
}

/**
 * \brief Main function to launch CPU based MMC photon simulation
 *
 * This is the main loop of the Monte Carlo photon simulation. This function
 * run a complete photon simulation session based on one set of user input.
 *
 * \param[out] cfg: the simulation configuration structure
 * \param[out] mesh: the mesh data structure
 * \param[out] tracer: the ray-tracer data structure
 */

int mmc_run_mp(mcconfig* cfg, tetmesh* mesh, raytracer* tracer) {
    MMC_ALIGN(16) RandType ran0[RAND_BUF_LEN];
    MMC_ALIGN(16) RandType ran1[RAND_BUF_LEN];
    unsigned int i, j;
    float raytri = 0.f, raytri0 = 0.f;
    unsigned int threadid = 0, ncomplete = 0, t0, dt, debuglevel = 0;
    visitor master = {0.f, 0.f, 0.f, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL};
    visitor_init(cfg, &master);
    mmc_error_reset();

    t0 = StartTimer();

    /* the CPU tracers launch from one source only: run the source srcid selects, and refuse
       what needs several sources at once (srcid 0 or <0, the adjoint outputs, which also launch
       the detectors), whose other slots were left empty, without the adjoint Jacobians */
    if (cfg->extrasrclen > 0 && cfg->srcdata) {
        if (cfg->srcid > 0 && cfg->srcid <= cfg->extrasrclen && !MCX_IS_ADJOINT_TYPE(cfg->outputtype)) {
            ExtraSrc* src = cfg->srcdata + (cfg->srcid - 1);
            float param2w = cfg->srcparam2.w;

            cfg->srcpos = src->srcpos;
            cfg->srcdir = src->srcdir;
            cfg->srcparam1 = src->srcparam1;
            cfg->srcparam2 = src->srcparam2;
            cfg->srcparam2.w = param2w;  /* srcparam2.w of srcdata holds the source element */

            if (src->srcparam2.w > 0.f) {
                cfg->e0 = (int)src->srcparam2.w;
            }
        } else if (cfg->extrasrclen > 1 || MCX_IS_ADJOINT_TYPE(cfg->outputtype) || cfg->srcid < 0) {
            MMC_ERROR(-4, "several sources at once (srcid 0 or -1), srcid=-2 and the adjoint outputs need a GPU backend (OpenCL or CUDA); on the CPU, select one source with srcid");
        }
    }

    /* RF forward (frequency domain) on the CPU: the branchless Badouel tracer deposits
       the imaginary part of the complex fluence into cfg->exportadjoint, laid out as
       mesh->weight, for its element- and node-based (-M s) and dual-grid (-M g) output */
    if (cfg->omega > 0.f && cfg->seed != SEED_FROM_FILE) {
        int nslots = (cfg->extrasrclen > cfg->srcnum) ? cfg->extrasrclen : cfg->srcnum;
        size_t datalen = (cfg->method == rtBLBadouelGrid) ? cfg->crop0.z : ((cfg->basisorder) ? mesh->nn : mesh->ne);

        if (!(cfg->method == rtBLBadouelGrid || cfg->method == rtBLBadouel)) {
            MMC_ERROR(-4, "RF (frequency-domain) simulation on the CPU needs the branch-less Badouel ray-tracer, -M s or -M g");
        }

        if (cfg->srctype == stPattern && cfg->srcnum > 1) {
            MMC_ERROR(-4, "RF (frequency-domain) simulation does not support multiple source patterns");
        }

        if (cfg->exportadjoint == NULL) {
            cfg->exportadjoint = (float*)calloc(datalen * cfg->maxgate * nslots, sizeof(float));

            if (cfg->exportadjoint == NULL) {
                MMC_ERROR(-4, "can not allocate the imaginary part of the RF output");
            }
        }
    }

    mcx_printheader(cfg);

    /* the output is summed as 64-bit fixed-point integers in the zero-initialized mesh->weight
       (and mesh->dref) and converted to double after the run; the scale bounds every element */
    mesh->fixedscale = mesh_fixedscale(cfg, mesh);

#if defined(MMC_LOGISTIC) || defined(MMC_SFMT)
    cfg->issaveseed = 0;
#endif
    dt = GetTimeMillis();
    MMCDEBUG(cfg, dlTime, (cfg->flog, "seed=%u\nsimulating ... \n", cfg->seed));

    if (cfg->debugphoton > 0) {
        debuglevel = cfg->debuglevel;
        cfg->debuglevel &= 0xFFFFEA00;
#ifdef _OPENMP
        omp_set_num_threads(1);
#endif
    }

    unsigned int* seeds = NULL;
    double* threadweight = NULL;   /**< the launched and absorbed weight of each thread and source */
    size_t* threaddet = NULL;      /**< the number of photons each thread detected */

    if (cfg->debuglevel & dlTraj) {
        if (cfg->exportdebugdata == NULL) {
            cfg->exportdebugdata = (float*)malloc(sizeof(float) * MCX_DEBUG_REC_LEN * cfg->maxjumpdebug);
        }

        cfg->debugdatalen = 0;
    }

    /***************************************************************************//**
    The master thread then spawn multiple work-threads depending on your
    OpenMP settings. By default, the total thread number (master + work) is
    your total CPU core number. For example, if you have a dual-core CPU,
    the total thread number is 2; if you have two quad-core CPUs, the total
    thread number is 8. If you want to set the total thread number manually,
    you need to set the OMP_NUM_THREADS environment variable. For example,
    \c OMP_NUM_THREADS=3 sets the total thread number to 3.
    *******************************************************************************/

    /** \subsection ssimu Parallel photon transport simulation */

    /* photon lifetimes vary widely, so -A 1 (the default) hands out small chunks of photons to the
       threads dynamically instead of splitting them evenly up front; -A 0 and -A 2 keep the static
       split, so each thread runs the same photons with its own random numbers and a fixed seed
       reproduces a run with the same number of threads */
#if defined(_OPENMP) && _OPENMP >= 200805
    omp_set_schedule((cfg->autopilot == 1) ? omp_sched_dynamic : omp_sched_static, (cfg->autopilot == 1) ? 64 : 0);
#endif

    #pragma omp parallel private(ran0,ran1,threadid,j)
    {
        visitor visit = {0.f, 0.f, 1.f / cfg->tstep, DET_PHOTON_BUF, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL};
#ifdef _MSC_VER
        ptrdiff_t id;   // MSVC's OpenMP 2.0 needs a signed loop index
#else
        size_t id;
#endif

#ifdef _OPENMP
        unsigned int threadnum = omp_get_num_threads();
#else
        unsigned int threadnum = 1;
#endif

        #pragma omp master
        {
            MMCHostRNG hostrng;

            seeds = (unsigned int*)malloc(sizeof(int) * threadnum * RAND_SEED_WORD_LEN);
            mmc_hostrng_seed(&hostrng, cfg->seed);

            for (i = 0; i < threadnum * RAND_SEED_WORD_LEN; i++) {
                seeds[i] = mmc_rand_uint32(&hostrng);
            }

            threadweight = (double*)calloc((size_t)threadnum * cfg->srcnum * 2, sizeof(double));
            threaddet = (size_t*)calloc(threadnum, sizeof(size_t));
        }
        #pragma omp barrier
        visit.reclen = (2 + ((cfg->ismomentum) > 0)) * mesh->prop + (cfg->issaveexit > 0) * 6 + 2;
        visitor_init(cfg, &visit);

        if (cfg->issavedet) {
            if (cfg->issaveseed) {
                visit.photonseed = calloc(visit.detcount, (sizeof(RandType) * RAND_BUF_LEN));
            }

            visit.partialpath = (float*)calloc(visit.detcount * visit.reclen, sizeof(float));
        }

#ifdef _OPENMP
        threadid = omp_get_thread_num();
#endif

        rng_init(ran0, ran1, seeds, threadid);

        if ((cfg->debuglevel & dlProgress) && threadid == 0) {
            mcx_progressbar(-0.f);
        }

        /*launch photons; the schedule (dynamic with -A 1, static with -A 0/2) is set above*/
        #pragma omp for reduction(+:raytri,raytri0) schedule(runtime)

        for (id = 0; id < cfg->nphoton; id++) {
            photontask task = {(size_t)id, tracer, mesh, cfg, ran0, ran1, &visit};

            /* after an error in any photon, skip the rest; it is raised after the parallel region */
            if (mmc_error_pending()) {
                continue;
            }

            visit.raytet = 0.f;
            visit.raytet0 = 0.f;

            if (id == cfg->debugphoton - 1) {
                cfg->debuglevel = debuglevel;
            }

            if (cfg->seed == SEED_FROM_FILE) {
                task.ran = ((RandType*)cfg->photonseed) + id * RAND_BUF_LEN;
            }

            /* the MATLAB/Python modules catch here the exception of an error in this photon,
               which can not leave the parallel region; the binary exits on an error instead */
            if (mmc_task_guard) {
                mmc_task_guard(mmc_run_photon, &task);
            } else {
                mmc_run_photon(&task);
            }

            raytri += visit.raytet;
            raytri0 += visit.raytet0;

            if (id == cfg->debugphoton - 1) {
                cfg->debuglevel &= 0xFFFFEA00;
            }

            #pragma omp atomic
            ncomplete++;

            if ((cfg->debuglevel & dlProgress) && threadid == 0) {
                mcx_progressbar((float)ncomplete / cfg->nphoton);
            }
        }

        /* the sums and the detected photons of the threads are merged in the order of the thread
           ids, not as each thread finishes, so the normalization and the detected photon list of a
           run with the static split are reproducible */
        for (j = 0; j < cfg->srcnum; j++) {
            threadweight[((size_t)threadid * cfg->srcnum + j) * 2] = visit.launchweight[j];
            threadweight[((size_t)threadid * cfg->srcnum + j) * 2 + 1] = visit.absorbweight[j];
        }

        threaddet[threadid] = visit.bufpos;
        #pragma omp barrier
        #pragma omp master
        {
            unsigned int t;

            for (t = 0; t < threadnum; t++) {
                for (j = 0; j < cfg->srcnum; j++) {
                    master.launchweight[j] += threadweight[((size_t)t * cfg->srcnum + j) * 2];
                    master.absorbweight[j] += threadweight[((size_t)t * cfg->srcnum + j) * 2 + 1];
                }

                master.detcount += (int)threaddet[t];
            }

            if (cfg->issavedet) {
                master.partialpath = (float*)calloc(master.detcount * visit.reclen, sizeof(float));

                if (cfg->issaveseed) {
                    master.photonseed = calloc(master.detcount, (sizeof(RandType) * RAND_BUF_LEN));
                }
            }
        }
        #pragma omp barrier

        if (cfg->issavedet) {
            size_t offset = 0;
            unsigned int t;

            for (t = 0; t < threadid; t++) {
                offset += threaddet[t];
            }

            memcpy(master.partialpath + offset * visit.reclen,
                   visit.partialpath, visit.bufpos * visit.reclen * sizeof(float));

            if (cfg->issaveseed)
                memcpy((unsigned char*)master.photonseed + offset * (sizeof(RandType)*RAND_BUF_LEN),
                       visit.photonseed, visit.bufpos * (sizeof(RandType)*RAND_BUF_LEN));

            #pragma omp master
            {
                master.bufpos = master.detcount;
                cfg->detectedcount = master.detcount;
            }
        }

        #pragma omp barrier
        visitor_clear(&visit);

        if (visit.partialpath) {
            free(visit.partialpath);
        }

        if (cfg->issaveseed && visit.photonseed) {
            free(visit.photonseed);
        }
    }

    free(threadweight);
    free(threaddet);

    if (seeds) {
        free(seeds);
    }

    /* an error raised by a photon is raised again now that the parallel region has ended */
    if (mmc_error_pending()) {
        free(master.partialpath);
        free(master.photonseed);
        visitor_clear(&master);
        mmc_raise_deferred();
    }

#ifdef USE_FIXEDPOINT
    {
        size_t datalen = (cfg->method == rtBLBadouelGrid) ? cfg->crop0.z : ((cfg->basisorder) ? mesh->nn : mesh->ne);

        if (mesh->weight) {
            mesh_fixedtodouble(mesh->weight, datalen * cfg->maxgate * cfg->srcnum, mesh->fixedscale);
        }

        if (cfg->issaveref && mesh->dref) {
            mesh_fixedtodouble(mesh->dref, (size_t)mesh->nf * cfg->maxgate * cfg->srcnum, mesh->fixedscale);
        }
    }
#endif

    /** \subsection sreport Post simulation */

    if ((cfg->debuglevel & dlProgress)) {
        mcx_progressbar(1.f);
    }

    dt = GetTimeMillis() - dt;
    MMCDEBUG(cfg, dlProgress, (cfg->flog, "\n"));
    MMCDEBUG(cfg, dlTime, (cfg->flog, "\tdone\t%d\n", dt));
    MMCDEBUG(cfg, dlTime, (cfg->flog, "speed ...\t"S_BOLD""S_BLUE"%.2f photon/ms"S_RESET", %.0f ray-tetrahedron tests (%.0f overhead, %.2f test/ms)\n", (double)cfg->nphoton / dt, raytri, raytri0, raytri / dt));

    if (cfg->issavedet) {
        MMC_FPRINTF(cfg->flog, "detected %d photons\n", cfg->detectedcount);
    }

    if (cfg->isnormalized) {
        double cur_normalizer, sum_normalizer = 0;

        for (j = 0; j < cfg->srcnum; j++) {
            cur_normalizer = mesh_normalize(mesh, cfg, master.absorbweight[j], master.launchweight[j], j);
            sum_normalizer += cur_normalizer;
            MMCDEBUG(cfg, dlTime, (cfg->flog, "source %d\ttotal simulated energy: %f\tabsorbed: "S_BOLD""S_BLUE"%5.5f%%"S_RESET"\tnormalizor=%g\n",
                                   j + 1, master.launchweight[j], 100.f * master.absorbweight[j] / master.launchweight[j], cur_normalizer));
        }

        cfg->his.normalizer = sum_normalizer / cfg->srcnum; // average normalizer value for all simulated sources
    }

    /* the summary the GPU backends print, also without -D T */
    {
        double etot = 0., eabs = 0.;

        for (j = 0; j < cfg->srcnum; j++) {
            etot += master.launchweight[j];
            eabs += master.absorbweight[j];
        }

        MMC_FPRINTF(cfg->flog, "total simulated energy: %.2f\tabsorbed: %5.5f%%\n(loss due to initial specular reflection is excluded in the total)\n",
                    etot, (etot > 0.) ? eabs / etot * 100. : 0.);
    }

#ifndef MCX_CONTAINER

    if (cfg->issave2pt && cfg->parentid == mpStandalone) {
        switch (cfg->outputtype) {
            case otFlux:
                MMCDEBUG(cfg, dlTime, (cfg->flog, "saving flux ..."));
                break;

            case otFluence:
                MMCDEBUG(cfg, dlTime, (cfg->flog, "saving fluence ..."));
                break;

            case otEnergy:
                MMCDEBUG(cfg, dlTime, (cfg->flog, "saving energy deposit ..."));
                break;
        }

        mesh_saveweight(mesh, cfg, 0);
    }

#endif

    if (cfg->exportdetected == NULL) {
        cfg->exportdetected = master.partialpath;
    }

    if (cfg->issaveseed && master.photonseed) {
        cfg->exportseed = (unsigned char*)malloc(cfg->detectedcount * sizeof(RandType) * RAND_BUF_LEN);
        memcpy(cfg->exportseed, master.photonseed, cfg->detectedcount * sizeof(RandType)*RAND_BUF_LEN);
        free(master.photonseed);
    }

    if (cfg->issavedet && cfg->parentid == mpStandalone) {
        MMCDEBUG(cfg, dlTime, (cfg->flog, "saving detected photons ..."));

#ifndef MCX_CONTAINER
        /* fill the header as mmc_run_cl does; the 4th parameter of mcx_savedetphoton is the append flag */
        cfg->his.totalphoton = cfg->nphoton;
        cfg->his.unitinmm = cfg->unitinmm;
        cfg->his.savedphoton = cfg->detectedcount;
        cfg->his.detected = cfg->detectedcount;
        cfg->his.seedbyte = (cfg->exportseed) ? (sizeof(RandType) * RAND_BUF_LEN) : 0;
        cfg->his.detnum = cfg->detnum;
        cfg->his.srcnum = cfg->srcnum;
        cfg->his.colcount = (2 + (cfg->ismomentum > 0)) * cfg->his.maxmedia + (cfg->issaveexit > 0) * 6 + 2; /* visit.reclen */
        mcx_savedetphoton(cfg->exportdetected, (void*)(cfg->exportseed), cfg->detectedcount, 0, cfg);
#endif

        if (cfg->issaveexit == 2) {
            float* detimage = (float*)calloc(cfg->detparam1.w * cfg->detparam2.w * cfg->maxgate, sizeof(float));
            mesh_getdetimage(detimage, cfg->exportdetected, cfg->detectedcount, cfg, mesh);
#ifndef MCX_CONTAINER
            mesh_savedetimage(detimage, cfg);
#endif
            free(detimage);
        }
    }

    if ((cfg->debuglevel & dlTraj) && cfg->exportdebugdata) {
        if (cfg->debugdatalen > cfg->maxjumpdebug) {
            MMC_FPRINTF(cfg->flog, S_RED "WARNING: the saved trajectory positions (%d) \
  are more than what your have specified (%d), please use the --maxjumpdebug option to specify a greater number\n" S_RESET
                        , cfg->debugdatalen, cfg->maxjumpdebug);
            cfg->debugdatalen = cfg->maxjumpdebug;
        } else {
            MMC_FPRINTF(cfg->flog, "saved %u trajectory positions, total: %d\t", cfg->debugdatalen, cfg->debugdatalen);
        }
    }

#ifndef MCX_CONTAINER

    if (cfg->issaveref) {
        MMCDEBUG(cfg, dlTime, (cfg->flog, "saving surface diffuse reflectance ..."));
        mesh_saveweight(mesh, cfg, 1);
    }

    if ((cfg->debuglevel & dlTraj) && cfg->parentid == mpStandalone && cfg->exportdebugdata) {
        MMC_FPRINTF(cfg->flog, "saving trajectory data to file ...\t");
        cfg->his.colcount = MCX_DEBUG_REC_LEN;
        cfg->his.savedphoton = cfg->debugdatalen;
        cfg->his.totalphoton = cfg->nphoton;
        cfg->his.detected = 0;  // this flag tells mcx_savedetphoton that the data is trajectory
        mcx_savedetphoton(cfg->exportdebugdata, NULL, cfg->debugdatalen, 0, cfg);
        MMC_FPRINTF(cfg->flog, "saving trajectory data complete : %d ms\n\n", GetTimeMillis() - t0);
    }

#endif

    MMCDEBUG(cfg, dlTime, (cfg->flog, "\tdone\t%d\n", GetTimeMillis() - t0));
    visitor_clear(&master);

    return 0;
}
