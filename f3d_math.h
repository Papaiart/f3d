/*
 * F3D physics engine - vector, quaternion and 3x3 matrix helpers.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: BSD-2-Clause (see LICENSE)
 * Everything is static inline so the header can be included anywhere without a library.
 * Conventions: right-handed, Y up, column vectors, quaternions (x, y, z, w) with w the scalar part.
 */
#ifndef F3D_MATH_H
#define F3D_MATH_H

#include <math.h>

#if defined(_MSC_VER) && !defined(__cplusplus)
#define F3_INLINE static __inline
#else
#define F3_INLINE static inline
#endif

typedef struct { float x, y, z; } f3_vec3;
typedef struct { float x, y, z, w; } f3_quat;
typedef struct { f3_vec3 c0, c1, c2; } f3_mat3; /* columns */

/* ---- vectors ---------------------------------------------------------------------------------------------- */

F3_INLINE f3_vec3 f3_v3(float x, float y, float z) { f3_vec3 v; v.x = x; v.y = y; v.z = z; return v; }
F3_INLINE f3_vec3 f3_v3_zero(void) { return f3_v3(0.0f, 0.0f, 0.0f); }
F3_INLINE f3_vec3 f3_add(f3_vec3 a, f3_vec3 b) { return f3_v3(a.x + b.x, a.y + b.y, a.z + b.z); }
F3_INLINE f3_vec3 f3_sub(f3_vec3 a, f3_vec3 b) { return f3_v3(a.x - b.x, a.y - b.y, a.z - b.z); }
F3_INLINE f3_vec3 f3_scale(f3_vec3 a, float s) { return f3_v3(a.x * s, a.y * s, a.z * s); }
F3_INLINE f3_vec3 f3_madd(f3_vec3 a, f3_vec3 b, float s) { return f3_v3(a.x + b.x * s, a.y + b.y * s, a.z + b.z * s); }
F3_INLINE f3_vec3 f3_neg(f3_vec3 a) { return f3_v3(-a.x, -a.y, -a.z); }
F3_INLINE f3_vec3 f3_mul(f3_vec3 a, f3_vec3 b) { return f3_v3(a.x * b.x, a.y * b.y, a.z * b.z); }
F3_INLINE float f3_dot(f3_vec3 a, f3_vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
F3_INLINE f3_vec3 f3_cross(f3_vec3 a, f3_vec3 b)
{
    return f3_v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
F3_INLINE float f3_len2(f3_vec3 a) { return f3_dot(a, a); }
F3_INLINE float f3_len(f3_vec3 a) { return sqrtf(f3_dot(a, a)); }
F3_INLINE f3_vec3 f3_normalize(f3_vec3 a)
{
    float l = f3_len(a);
    return l > 1e-20f ? f3_scale(a, 1.0f / l) : f3_v3(0.0f, 1.0f, 0.0f);
}
F3_INLINE float f3_minf(float a, float b) { return a < b ? a : b; }
F3_INLINE float f3_maxf(float a, float b) { return a > b ? a : b; }
F3_INLINE float f3_clampf(float v, float lo, float hi) { return v < lo ? lo : v > hi ? hi : v; }
F3_INLINE f3_vec3 f3_min(f3_vec3 a, f3_vec3 b) { return f3_v3(f3_minf(a.x, b.x), f3_minf(a.y, b.y), f3_minf(a.z, b.z)); }
F3_INLINE f3_vec3 f3_max(f3_vec3 a, f3_vec3 b) { return f3_v3(f3_maxf(a.x, b.x), f3_maxf(a.y, b.y), f3_maxf(a.z, b.z)); }
F3_INLINE f3_vec3 f3_abs(f3_vec3 a) { return f3_v3(fabsf(a.x), fabsf(a.y), fabsf(a.z)); }
F3_INLINE f3_vec3 f3_lerp(f3_vec3 a, f3_vec3 b, float t) { return f3_madd(a, f3_sub(b, a), t); }
F3_INLINE float f3_comp(f3_vec3 v, int i) { return i == 0 ? v.x : i == 1 ? v.y : v.z; }

/* Two unit vectors that make an orthonormal basis with n (n must be unit length). */
F3_INLINE void f3_basis(f3_vec3 n, f3_vec3 *t1, f3_vec3 *t2)
{
    /* Duff et al. 2017, "Building an Orthonormal Basis, Revisited" */
    float sign = n.z >= 0.0f ? 1.0f : -1.0f;
    float a = -1.0f / (sign + n.z), b = n.x * n.y * a;
    *t1 = f3_v3(1.0f + sign * n.x * n.x * a, sign * b, -sign * n.x);
    *t2 = f3_v3(b, sign + n.y * n.y * a, -n.y);
}

/* ---- quaternions ------------------------------------------------------------------------------------------ */

F3_INLINE f3_quat f3_q(float x, float y, float z, float w) { f3_quat q; q.x = x; q.y = y; q.z = z; q.w = w; return q; }
F3_INLINE f3_quat f3_q_identity(void) { return f3_q(0.0f, 0.0f, 0.0f, 1.0f); }
F3_INLINE f3_quat f3_q_mul(f3_quat a, f3_quat b)
{
    return f3_q(a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
                a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
                a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
                a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z);
}
F3_INLINE f3_quat f3_q_conj(f3_quat q) { return f3_q(-q.x, -q.y, -q.z, q.w); }
F3_INLINE f3_quat f3_q_normalize(f3_quat q)
{
    float l = sqrtf(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w);
    if (l < 1e-20f) return f3_q_identity();
    l = 1.0f / l;
    return f3_q(q.x * l, q.y * l, q.z * l, q.w * l);
}
F3_INLINE f3_quat f3_q_axis_angle(f3_vec3 axis, float radians)
{
    f3_vec3 a = f3_normalize(axis);
    float s = sinf(radians * 0.5f);
    return f3_q(a.x * s, a.y * s, a.z * s, cosf(radians * 0.5f));
}
F3_INLINE f3_vec3 f3_rotate(f3_quat q, f3_vec3 v)
{
    /* v + 2w (u x v) + 2 u x (u x v) */
    f3_vec3 u = f3_v3(q.x, q.y, q.z);
    f3_vec3 t = f3_scale(f3_cross(u, v), 2.0f);
    return f3_add(f3_add(v, f3_scale(t, q.w)), f3_cross(u, t));
}
F3_INLINE f3_vec3 f3_unrotate(f3_quat q, f3_vec3 v) { return f3_rotate(f3_q_conj(q), v); }
/* q advanced by angular velocity w (world space) over h seconds, normalized */
F3_INLINE f3_quat f3_q_integrate(f3_quat q, f3_vec3 w, float h)
{
    f3_quat dq = f3_q_mul(f3_q(w.x, w.y, w.z, 0.0f), q);
    float k = 0.5f * h;
    return f3_q_normalize(f3_q(q.x + dq.x * k, q.y + dq.y * k, q.z + dq.z * k, q.w + dq.w * k));
}

/* ---- 3x3 matrices ----------------------------------------------------------------------------------------- */

F3_INLINE f3_mat3 f3_q_to_mat3(f3_quat q)
{
    float xx = q.x * q.x, yy = q.y * q.y, zz = q.z * q.z;
    float xy = q.x * q.y, xz = q.x * q.z, yz = q.y * q.z, wx = q.w * q.x, wy = q.w * q.y, wz = q.w * q.z;
    f3_mat3 m;
    m.c0 = f3_v3(1.0f - 2.0f * (yy + zz), 2.0f * (xy + wz), 2.0f * (xz - wy));
    m.c1 = f3_v3(2.0f * (xy - wz), 1.0f - 2.0f * (xx + zz), 2.0f * (yz + wx));
    m.c2 = f3_v3(2.0f * (xz + wy), 2.0f * (yz - wx), 1.0f - 2.0f * (xx + yy));
    return m;
}
F3_INLINE f3_vec3 f3_m3_mul(const f3_mat3 *m, f3_vec3 v)
{
    return f3_add(f3_add(f3_scale(m->c0, v.x), f3_scale(m->c1, v.y)), f3_scale(m->c2, v.z));
}
F3_INLINE f3_vec3 f3_m3_tmul(const f3_mat3 *m, f3_vec3 v) /* transpose(m) * v */
{
    return f3_v3(f3_dot(m->c0, v), f3_dot(m->c1, v), f3_dot(m->c2, v));
}
/* R diag(d) R^T: a local diagonal tensor (inertia) in world space */
F3_INLINE f3_mat3 f3_m3_rotate_diagonal(const f3_mat3 *r, f3_vec3 d)
{
    f3_mat3 a, m; /* a = R diag(d) */
    a.c0 = f3_scale(r->c0, d.x);
    a.c1 = f3_scale(r->c1, d.y);
    a.c2 = f3_scale(r->c2, d.z);
    /* m = a R^T; column j of m = a * (row j of R) */
    m.c0 = f3_m3_mul(&a, f3_v3(r->c0.x, r->c1.x, r->c2.x));
    m.c1 = f3_m3_mul(&a, f3_v3(r->c0.y, r->c1.y, r->c2.y));
    m.c2 = f3_m3_mul(&a, f3_v3(r->c0.z, r->c1.z, r->c2.z));
    return m;
}

#endif
