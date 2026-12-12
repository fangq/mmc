#ifndef _MMC_OPTIX_LAUNCHPARAM_H
#define _MMC_OPTIX_LAUNCHPARAM_H

#include <limits>     // (std::numeric_limits<T>::max)(): <windows.h> defines a max() macro

typedef unsigned int uint;      // glibc defines it as well; MSVC does not

/* ExtraSrc is also defined in mmc_utils.h; define here only for device-only includes */
#ifndef MCX_EXTRASRC_DEFINED
#define MCX_EXTRASRC_DEFINED
/**
 * @brief struct for extra (adjoint) source parameters
 */
typedef struct MCX_ExtraSrc {
    float4 srcpos;      /**< position (x,y,z) and importance weight (w) */
    float4 srcdir;      /**< direction (x,y,z) and focal length (w) */
    float4 srcparam1;   /**< source parameters set 1: x=radius for disk source */
    float4 srcparam2;   /**< source parameters set 2 */
} ExtraSrc;
#endif

/* maximum property number; the launch parameters, mostly this table, must stay within the
   OptiX limit (MMCParam of 64192 bytes works, 16 bytes more fails pipeline creation) */
#define MAX_OPTIX_PROP     3968

#define MCX_SRC_PENCIL     0  /**<  default-Pencil beam src, no param */
#define MCX_SRC_ISOTROPIC  1  /**<  isotropic source, no param */
#define MCX_SRC_CONE       2  /**<  uniform cone, srcparam1.x=max zenith angle in rad */
#define MCX_SRC_GAUSSIAN   3  /**<  Gaussian beam, srcparam1.x=sigma */
#define MCX_SRC_PLANAR     4  /**<  quadrilateral src, vectors spanned by srcparam{1}.{x,y,z} */
#define MCX_SRC_PATTERN    5  /**<  same as above, load srcpattern as intensity */
#define MCX_SRC_FOURIER    6  /**<  same as above, srcparam1.w and 2.w defines the spatial freq in x/y */
#define MCX_SRC_ARCSINE    7  /**<  same as isotropic, but more photons near the pole dir */
#define MCX_SRC_DISK       8  /**<  uniform 2D disk along v */
#define MCX_SRC_FOURIERX   9  /**<  same as Fourier, except the v1/v2 and v are orthogonal */
#define MCX_SRC_FOURIERX2D 10 /**<  2D (sin(kx*x+phix)*sin(ky*y+phiy)+1)/2 */
#define MCX_SRC_ZGAUSSIAN  11 /**<  Gaussian zenith anglular distribution */
#define MCX_SRC_LINE       12 /**<  a non-directional line source */
#define MCX_SRC_SLIT       13 /**<  a collimated line source */
#define MCX_SRC_PENCILARRAY 14 /**<  a rectangular array of pencil beams */
#define MCX_SRC_PATTERN3D  15  /**<  a 3D pattern source, starting from srcpos, srcparam1.{x,y,z} define the x/y/z dimensions */
#define MCX_SRC_HYPERBOLOID 16 /**<  a hyperboloid Gaussian beam, srcparam1.x=waist radius, .y=distance to the waist, .z=Rayleigh range */
#define MCX_SRC_RING       17  /**<  a ring or a ring sector, srcparam1.x/y=outer/inner radius, .z/.w=angular range */

constexpr unsigned int INITIAL_MEDIUM_UNKNOWN = (std::numeric_limits<unsigned int>::max)();
constexpr unsigned int AMBIENT_MEDIUM_ID = 0;
constexpr unsigned int DEAD_MEDIUM_ID = (std::numeric_limits<unsigned int>::max)() - 1;

/**
 * @brief struct for medium optical properties
 */
typedef struct __align__(16) MCX_medium {
    float mua;                     /**<absorption coeff in 1/mm unit*/
    float mus;                     /**<scattering coeff in 1/mm unit*/
    float g;                       /**<anisotropy*/
    float n;                       /**<refractive index*/
} Medium;

/**
 * @brief struct for simulation configuration paramaters
 */
typedef struct __align__(16) MMC_Parameter {
    OptixTraversableHandle gashandle;

    CUdeviceptr seedbuffer;             /**< rng seed for each thread */
    CUdeviceptr outputbuffer;

    int    srctype;
    float4 srcparam1;
    float4 srcparam2;

    float3 srcpos;
    float3 srcdir;
    float3 nmin;
    float3 nmax;
    uint4 crop0;
    float dstep;
    float tstart, tend;
    float Rtstep;
    int maxgate;
    unsigned int mediumid0;             /**< initial medium type */

    uint isreflect;
    int outputtype;

    int threadphoton;
    int oddphoton;

    float omega;                   /**< RF modulation angular frequency (rad/s) */
    float oneoverc0;               /**< 1/C0 = 3.335640951981520e-12 s/mm */
    int srcid;                     /**< < 0 for multi-source mode */
    int extrasrclen;               /**< number of extra sources */
    CUdeviceptr srcdatabuffer;     /**< device pointer to extra source array (ExtraSrc) */
    CUdeviceptr detposbuffer;      /**< detectors: x, y, z, radius (float4, detnum) */
    CUdeviceptr detbuffer;         /**< detected photons: a uint counter, then maxdetphoton records */
    CUdeviceptr ppathbuffer;       /**< per-thread scratch: nscat and ppath per medium, initial weight */
    int issavedet;                 /**< 1 to save detected photons */
    int issaveexit;                /**< 1 to save the exit positions and directions */
    int detnum;                    /**< number of detectors */
    int maxdetphoton;              /**< size of the detected photon buffer */
    int maxmedia;                  /**< number of media, excluding 0 */
    float focus;                   /**< srcdir.w: focal length of a wide-field source, nan: isotropic, -inf: Lambertian */
    int srcnum;                    /**< number of patterns sharing the photons of a pattern source */
    CUdeviceptr srcpattern;        /**< pattern source intensities, srcnum per pixel (srcnum>1) */
    CUdeviceptr slotbuffer;        /**< per-thread pattern pixel (srcnum>1) of the current photon */
    CUdeviceptr energybuffer;      /**< per-thread launched/escaped energy of each pattern (srcnum>1) */
    CUdeviceptr voxtypebuffer;     /**< the medium label of each grid voxel, for the J_mus/J_musp chain rule */
    int savevoxtype;               /**< 1 to record the medium label of each voxel (-O U/V/Q) */
    CUdeviceptr trajbuffer;        /**< trajectories (-D M): a uint counter, then maxjumpdebug records */
    CUdeviceptr photonidbuffer;    /**< per-thread index of the current photon, for the trajectory records */
    int savetraj;                  /**< 1 to save the photon trajectories (-D M) */
    int maxjumpdebug;              /**< the number of trajectory records the buffer holds */
    float fixedscale;              /**< USE_FIXEDPOINT: integer units per unit of output, a power of 2 */

    Medium medium[MAX_OPTIX_PROP];
} MMCParam;

struct TriangleMeshSBTData {
    /**< x,y,z: face normal; w: front(upper 2-byte) and
     * back(lower 2-byte) face medium type */
    float4* fnorm;
};

#endif
