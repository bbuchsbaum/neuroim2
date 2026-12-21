// Read-only access to a double vector without duplicating its payload.
//
// The voxel data of a dense image usually arrives here as an ALTREP wrapper
// that shares its payload (`x@.Data`, or the S4 object itself). Up to R 4.5,
// REAL_RO() on such a wrapper returned a pointer to the shared payload. From
// R 4.6 the wrapper class makes a private copy even for a read-only pointer
// (wrapper_Dataptr() in src/main/altclasses.c), and REAL_GET_REGION() asks for
// that pointer too, so both cost a full image. REAL_ELT() is what still reads
// the shared payload in place.
//
// RoDoubles hands out a direct pointer where that is free and otherwise copies
// the requested block, element by element, into a buffer the caller owns.
// block() and elt() use the R API: call them from the main thread only.

#ifndef NEUROIM2_RO_DOUBLE_H
#define NEUROIM2_RO_DOUBLE_H

#include <Rinternals.h>
#include <Rversion.h>

class RoDoubles {
public:
    // `x` must be a REALSXP that outlives this object.
    explicit RoDoubles(SEXP x) : x_(x), p_(nullptr) {
#if R_VERSION >= R_Version(4, 6, 0)
        if (!ALTREP(x)) p_ = REAL_RO(x);
#else
        p_ = REAL_RO(x);
#endif
    }

    // True when block() never touches the buffer.
    bool direct() const { return p_ != nullptr; }

    double elt(R_xlen_t i) const { return p_ ? p_[i] : REAL_ELT(x_, i); }

    // Pointer to elements [start, start + n). `buf` must hold n doubles
    // unless direct(); it is written only when a copy is needed.
    const double* block(R_xlen_t start, R_xlen_t n, double* buf) const {
        if (p_) return p_ + start;
        for (R_xlen_t i = 0; i < n; ++i) buf[i] = REAL_ELT(x_, start + i);
        return buf;
    }

private:
    SEXP x_;
    const double* p_;
};

#endif
