/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 * Copyright by The HDF Group.                                               *
 * All rights reserved.                                                      *
 *                                                                           *
 * This file is part of HDF5.  The full HDF5 copyright notice, including     *
 * terms governing use, modification, and redistribution, is contained in    *
 * the LICENSE file, which can be found at the root of the source code       *
 * distribution tree, or in https://www.hdfgroup.org/licenses.               *
 * If you do not have access to either file, you may request a copy from     *
 * help@hdfgroup.org.                                                        *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "H5Zmodule.h" /* This source code file is part of the H5Z module */

#include "H5private.h"   /* Generic Functions			*/
#include "H5Eprivate.h"  /* Error handling		  	*/
#include "H5MMprivate.h" /* Memory management			*/
#include "H5Zpkg.h"      /* Data filters				*/

#ifdef H5_HAVE_FILTER_DEFLATE

#if defined(H5_HAVE_ZLIB_H) && !defined(H5_ZLIB_HEADER)
#define H5_ZLIB_HEADER "zlib.h"
#endif
#if defined(H5_ZLIB_HEADER)
#include H5_ZLIB_HEADER /* "zlib.h" */
#endif
#ifdef H5_HAVE_LIBDEFLATE_H
#include <libdeflate.h>
#include <pthread.h>

typedef struct H5Z_libdeflate_comp_tls_t {
    struct libdeflate_compressor *comp;
    int                           level;
} H5Z_libdeflate_comp_tls_t;

static pthread_key_t  H5Z_libdeflate_comp_key_g;
static pthread_once_t H5Z_libdeflate_comp_once_g    = PTHREAD_ONCE_INIT;
static int            H5Z_libdeflate_comp_enabled_g = -1;

static void
H5Z__libdeflate_comp_destroy(void *p)
{
    H5Z_libdeflate_comp_tls_t *c = (H5Z_libdeflate_comp_tls_t *)p;
    if (c) {
        if (c->comp)
            libdeflate_free_compressor(c->comp);
        free(c);
    }
}

static void
H5Z__libdeflate_comp_key_init(void)
{
    (void)pthread_key_create(&H5Z_libdeflate_comp_key_g, H5Z__libdeflate_comp_destroy);
    const char *env               = getenv("H5Z_P1_LIBDEFLATE_COMP");
    H5Z_libdeflate_comp_enabled_g = (env && env[0] == '0') ? 0 : 1;
}

static struct libdeflate_compressor *
H5Z__libdeflate_get_compressor(int level)
{
    (void)pthread_once(&H5Z_libdeflate_comp_once_g, H5Z__libdeflate_comp_key_init);
    if (!H5Z_libdeflate_comp_enabled_g)
        return NULL;
    H5Z_libdeflate_comp_tls_t *c =
        (H5Z_libdeflate_comp_tls_t *)pthread_getspecific(H5Z_libdeflate_comp_key_g);
    if (!c) {
        c = (H5Z_libdeflate_comp_tls_t *)calloc(1, sizeof(*c));
        if (!c)
            return NULL;
        c->level = -1;
        (void)pthread_setspecific(H5Z_libdeflate_comp_key_g, c);
    }
    if (!c->comp || c->level != level) {
        if (c->comp)
            libdeflate_free_compressor(c->comp);
        c->comp  = libdeflate_alloc_compressor(level);
        c->level = c->comp ? level : -1;
    }
    return c->comp;
}
#endif

/* Local function prototypes */
static size_t H5Z__filter_deflate(unsigned flags, size_t cd_nelmts, const unsigned cd_values[], size_t nbytes,
                                  size_t *buf_size, void **buf);

/* This message derives from H5Z */
const H5Z_class3_t H5Z_DEFLATE[1] = {{
    H5Z_CLASS_T_VERS_3,  /* H5Z_class_t version */
    H5Z_FILTER_DEFLATE,  /* Filter id number		*/
    1,                   /* encoder_present flag (set to true) */
    1,                   /* decoder_present flag (set to true) */
    "deflate",           /* Filter name for debugging	*/
    NULL,                /* The "can apply" callback     */
    NULL,                /* The "set local" callback     */
    H5Z__filter_deflate, /* The actual filter function	*/
    H5Z_FEAT_FILTER_THREADSAFE |
        H5Z_FEAT_FILTER_NO_H5_CALLS, /* Feature flags - thread-safe and does not *re*-enter the HDF5 API */
}};

/*-------------------------------------------------------------------------
 * Function:	H5Z__filter_deflate
 *
 * Purpose:	Implement an I/O filter around the 'deflate' algorithm in
 *              libz
 *
 * Return:	Success: Size of buffer filtered
 *		Failure: 0
 *
 *-------------------------------------------------------------------------
 */
static size_t
H5Z__filter_deflate(unsigned flags, size_t cd_nelmts, const unsigned cd_values[], size_t nbytes,
                    size_t *buf_size, void **buf)
{
    void  *outbuf = NULL; /* Pointer to new buffer */
    int    status;        /* Status from zlib operation */
    size_t ret_value = 0; /* Return value */

    FUNC_ENTER_PACKAGE

    /* Sanity check */
    assert(*buf_size > 0);
    assert(buf);
    assert(*buf);

    /* Check arguments */
    if (cd_nelmts != 1 || cd_values[0] > 9)
        HGOTO_ERROR(H5E_ARGS, H5E_BADVALUE, 0, "invalid deflate aggression level");

    if (flags & H5Z_FLAG_REVERSE) {
        /* Input; uncompress */
#ifdef H5_HAVE_LIBDEFLATE_H
        /* Decompress the whole buffer at once with libdeflate. The output size is
         * not recorded, so start from the size of the buffer the data came in
         * (when reading a chunk, at least the size of the unfiltered chunk) and
         * grow it if that is too small. Like zlib, libdeflate verifies the
         * stream's checksum and ignores anything after the end of the stream. */
        struct libdeflate_decompressor *decompressor;
        enum libdeflate_result          result;
        size_t                          nalloc = MAX(*buf_size, nbytes);
        size_t                          nin = 0, nout = 0;

        if (NULL == (decompressor = libdeflate_alloc_decompressor()))
            HGOTO_ERROR(H5E_RESOURCE, H5E_NOSPACE, 0, "memory allocation failed for deflate uncompression");
        for (;;) {
            if (NULL == (outbuf = H5MM_malloc(nalloc))) {
                libdeflate_free_decompressor(decompressor);
                HGOTO_ERROR(H5E_RESOURCE, H5E_NOSPACE, 0,
                            "memory allocation failed for deflate uncompression");
            }
            result = libdeflate_zlib_decompress_ex(decompressor, *buf, nbytes, outbuf, nalloc, &nin, &nout);
            if (result != LIBDEFLATE_INSUFFICIENT_SPACE || nalloc > SIZE_MAX / 2)
                break;
            outbuf = H5MM_xfree(outbuf);
            nalloc *= 2;
        }
        libdeflate_free_decompressor(decompressor);
        if (result != LIBDEFLATE_SUCCESS)
            HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "inflate() failed");

        /* Free the input buffer */
        H5MM_xfree(*buf);

        /* Set return values */
        *buf      = outbuf;
        outbuf    = NULL;
        *buf_size = nalloc;
        ret_value = nout;
#else
#if defined(H5_HAVE_ZLIBNG_H)
        zng_stream z_strm; /* zlib parameters */
#else
        z_stream z_strm; /* zlib parameters */
#endif
        size_t nalloc = *buf_size; /* Number of bytes for output (compressed) buffer */

        /* Allocate space for the compressed buffer */
        if (NULL == (outbuf = H5MM_malloc(nalloc)))
            HGOTO_ERROR(H5E_RESOURCE, H5E_NOSPACE, 0, "memory allocation failed for deflate uncompression");

        /* Set the uncompression parameters */
        memset(&z_strm, 0, sizeof(z_strm));
        z_strm.next_in = (Bytef *)*buf;
        H5_CHECKED_ASSIGN(z_strm.avail_in, unsigned, nbytes, size_t);
        z_strm.next_out = (Bytef *)outbuf;
        H5_CHECKED_ASSIGN(z_strm.avail_out, unsigned, nalloc, size_t);

        /* Initialize the uncompression routines */
#if defined(H5_HAVE_ZLIBNG_H)
        if (Z_OK != zng_inflateInit(&z_strm))
            HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "inflateInit() failed");
#else
        if (Z_OK != inflateInit(&z_strm))
            HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "inflateInit() failed");
#endif

        /* Loop to uncompress the buffer */
        do {
            /* Uncompress some data */
#if defined(H5_HAVE_ZLIBNG_H)
            status = zng_inflate(&z_strm, Z_SYNC_FLUSH);
#else
            status = inflate(&z_strm, Z_SYNC_FLUSH);
#endif

            /* Check if we are done uncompressing data */
            if (Z_STREAM_END == status)
                break; /*done*/

            /* Check for error */
            if (Z_OK != status) {
#if defined(H5_HAVE_ZLIBNG_H)
                (void)zng_inflateEnd(&z_strm);
#else
                (void)inflateEnd(&z_strm);
#endif
                HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "inflate() failed");
            }
            else {
                /* If we're not done and just ran out of buffer space, get more */
                if (0 == z_strm.avail_out) {
                    void *new_outbuf; /* Pointer to new output buffer */

                    /* Allocate a buffer twice as big */
                    nalloc *= 2;
                    if (NULL == (new_outbuf = H5MM_realloc(outbuf, nalloc))) {
#if defined(H5_HAVE_ZLIBNG_H)
                        (void)zng_inflateEnd(&z_strm);
#else
                        (void)inflateEnd(&z_strm);
#endif
                        HGOTO_ERROR(H5E_RESOURCE, H5E_NOSPACE, 0,
                                    "memory allocation failed for deflate uncompression");
                    } /* end if */
                    outbuf = new_outbuf;

                    /* Update pointers to buffer for next set of uncompressed data */
                    z_strm.next_out  = (unsigned char *)outbuf + z_strm.total_out;
                    z_strm.avail_out = (uInt)(nalloc - z_strm.total_out);
                } /* end if */
            }     /* end else */
        } while (status == Z_OK);

        /* Free the input buffer */
        H5MM_xfree(*buf);

        /* Set return values */
        *buf      = outbuf;
        outbuf    = NULL;
        *buf_size = nalloc;
        ret_value = z_strm.total_out;

        /* Finish uncompressing the stream */
#if defined(H5_HAVE_ZLIBNG_H)
        (void)zng_inflateEnd(&z_strm);
#else
        (void)inflateEnd(&z_strm);
#endif
#endif /* H5_HAVE_LIBDEFLATE_H */
    }  /* end if */
    else {
        /*
         * Output; compress but fail if the result would be larger than the
         * input.  The library doesn't provide in-place compression, so we
         * must allocate a separate buffer for the result.
         */
        const Bytef *z_src = (const Bytef *)(*buf);
        Bytef       *z_dst; /*destination buffer		*/
#if defined(H5_HAVE_ZLIBNG_H)
        size_t z_dst_buf_size = zng_compressBound(nbytes); /* 5730 */
        size_t z_dst_nbytes   = z_dst_buf_size;
#else
        if ((size_t)(uLong)nbytes != nbytes)
            HGOTO_ERROR(H5E_ARGS, H5E_BADVALUE, 0, "nbytes too large to cast to uLong for zlib compression");
        uLongf z_dst_buf_size = (uLongf)compressBound((uLong)nbytes);
        uLongf z_dst_nbytes   = z_dst_buf_size;
#endif
        uLong z_src_nbytes = (uLong)nbytes;
        int   aggression; /* Compression aggression setting */

        /* Set the compression aggression level */
        H5_CHECKED_ASSIGN(aggression, int, cd_values[0], unsigned);

#ifdef H5_HAVE_LIBDEFLATE_H
        {
            struct libdeflate_compressor *comp = H5Z__libdeflate_get_compressor(aggression);
            if (comp) {
                size_t bound = libdeflate_zlib_compress_bound(comp, nbytes);
                /* Ensure at least +4 bytes slack so Fletcher-32 can append in-place */
                size_t alloc_sz = bound + 4;
                if (NULL == (outbuf = H5MM_malloc(alloc_sz)))
                    HGOTO_ERROR(H5E_RESOURCE, H5E_NOSPACE, 0,
                                "unable to allocate libdeflate destination buffer");
                size_t comp_len = libdeflate_zlib_compress(comp, *buf, nbytes, outbuf, bound);
                if (comp_len == 0)
                    HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "libdeflate_zlib_compress() failed");
                H5MM_xfree(*buf);
                *buf      = outbuf;
                outbuf    = NULL;
                *buf_size = alloc_sz;
                ret_value = comp_len;
                goto done;
            }
        }
#endif

        /* Allocate output (compressed) buffer */
        if (NULL == (outbuf = H5MM_malloc(z_dst_nbytes)))
            HGOTO_ERROR(H5E_RESOURCE, H5E_NOSPACE, 0, "unable to allocate deflate destination buffer");
        z_dst = (Bytef *)outbuf;

        /* Perform compression from the source to the destination buffer */
#if defined(H5_HAVE_ZLIBNG_H)
        status = zng_compress2(z_dst, &z_dst_nbytes, z_src, z_src_nbytes, aggression);
#else
        status = compress2(z_dst, &z_dst_nbytes, z_src, z_src_nbytes, aggression);
#endif

        /* Check for various zlib errors */
        if (Z_BUF_ERROR == status)
            HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "overflow");
        else if (Z_MEM_ERROR == status)
            HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "deflate memory error");
        else if (Z_OK != status)
            HGOTO_ERROR(H5E_PLINE, H5E_CANTINIT, 0, "other deflate error");
        /* Successfully uncompressed the buffer */
        else {
            /* Free the input buffer */
            H5MM_xfree(*buf);

            /* Set return values */
            *buf   = outbuf;
            outbuf = NULL;
            H5_CHECK_OVERFLOW(z_dst_buf_size, uLongf, size_t);
            *buf_size = (size_t)z_dst_buf_size;
            ret_value = z_dst_nbytes;
        } /* end else */
    }     /* end else */

done:
    if (outbuf)
        H5MM_xfree(outbuf);
    FUNC_LEAVE_NOAPI(ret_value)
}
#endif /* H5_HAVE_FILTER_DEFLATE */
