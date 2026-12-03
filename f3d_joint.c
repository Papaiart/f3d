/*
 * F3D physics engine - joints: ball, hinge, slider, fixed and distance, with limits, motors and springs.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: BSD-2-Clause (see LICENSE)
 *
 * A joint is a set of velocity constraints solved by sequential impulses next to the contacts, with the impulses
 * kept from step to step (warm starting). Unlike contacts they get no Baumgarte bias: once the bodies have moved,
 * a few passes of non-linear Gauss-Seidel correct what is left of the errors in the positions directly, so a
 * joint never turns its error into speed. Limits are speculative like contacts: a joint still short of its limit
 * may reach it in this substep and no further. The anchor point (3 rows), the turning of a fixed joint or a
 * slider (3 rows) and the two rows that keep a hinge's axes aligned are each solved as one block.
 */
#include "f3d_internal.h"

#include <string.h>

f3_joint_def f3_joint_def_default(void)
{
    f3_joint_def d;
    memset(&d, 0, sizeof d);
    d.type = F3_JOINT_BALL;
    d.axis = f3_v3(0.0f, 1.0f, 0.0f);
    d.spring_damping = 0.1f;
    return d;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* what a joint measures                                                                                        */
/* ------------------------------------------------------------------------------------------------------------ */

static void pose(const f3_body *b, f3_vec3 *p, f3_quat *q)
{
    if (b) {
        *p = b->position;
        *q = b->orientation;
    } else { /* the world */
        *p = f3_v3_zero();
        *q = f3_q_identity();
    }
}

/* how far b has turned from where the joint holds it, in a's frame, w >= 0 (the shorter way round) */
static f3_quat rotation_error(const f3_joint *j, f3_quat qa, f3_quat qb)
{
    f3_quat e = f3_q_mul(f3_q_mul(f3_q_conj(qa), qb), f3_q_conj(j->reference));
    if (e.w < 0.0f) e = f3_q(-e.x, -e.y, -e.z, -e.w);
    return e;
}

static float value_at(const f3_joint *j, f3_vec3 pa, f3_quat qa, f3_vec3 pb, f3_quat qb)
{
    f3_vec3 d = f3_sub(f3_add(pb, f3_rotate(qb, j->local_anchor_b)), f3_add(pa, f3_rotate(qa, j->local_anchor_a)));
    switch (j->type) {
    case F3_JOINT_HINGE: {
        /* the twist about the axis: the rotation's part along it */
        f3_quat e = rotation_error(j, qa, qb);
        return 2.0f * atan2f(f3_dot(f3_v3(e.x, e.y, e.z), j->local_axis_a), e.w);
    }
    case F3_JOINT_SLIDER: return f3_dot(d, f3_rotate(qa, j->local_axis_a));
    case F3_JOINT_DISTANCE: return f3_len(d);
    default: return 0.0f;
    }
}

float f3_joint_value(const f3_joint *joint)
{
    f3_vec3 pa, pb;
    f3_quat qa, qb;
    pose(joint->a, &pa, &qa);
    pose(joint->b, &pb, &qb);
    return value_at(joint, pa, qa, pb, qb);
}

void f3_joint_wake(f3_joint *joint)
{
    if (joint->a) f3_body_wake(joint->a);
    f3_body_wake(joint->b);
}

void f3_joint_set_limit(f3_joint *joint, int enable, float lower, float upper)
{
    joint->enable_limit = enable;
    joint->lower = f3_minf(lower, upper);
    joint->upper = f3_maxf(lower, upper);
    if (!enable) joint->lower_impulse = joint->upper_impulse = 0.0f;
    f3_joint_wake(joint);
}

void f3_joint_set_motor(f3_joint *joint, int enable, float speed, float max_force)
{
    joint->enable_motor = enable;
    joint->motor_speed = speed;
    joint->max_motor_force = f3_maxf(max_force, 0.0f);
    if (!enable) joint->motor_impulse = 0.0f;
    f3_joint_wake(joint);
}

void f3_joint_set_spring(f3_joint *joint, float hz, float damping, float length)
{
    joint->spring_hz = f3_maxf(hz, 0.0f);
    joint->spring_damping = f3_maxf(damping, 0.0f);
    if (length > 0.0f) joint->length = length;
    f3_joint_wake(joint);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* blocks                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

static float *at(f3_mat3 *m, int row, int col)
{
    f3_vec3 *c = col == 0 ? &m->c0 : col == 1 ? &m->c1 : &m->c2;
    return row == 0 ? &c->x : row == 1 ? &c->y : &c->z;
}

/*
 * The inverse of a symmetric positive semi-definite K. It is singular only where both bodies cannot turn about a
 * world axis (rotation locks, which are world axes), and then the rows and columns of those axes are zero: the
 * rest is inverted on its own, and nothing is pushed along the locked axes.
 */
static f3_mat3 inverse_psd(const f3_mat3 *k)
{
    f3_mat3 m = *k, inv;
    memset(&inv, 0, sizeof inv);
    float trace = m.c0.x + m.c1.y + m.c2.z;
    if (trace <= 0.0f) return inv;
    int axes[3], n = 0;
    for (int i = 0; i < 3; i++)
        if (*at(&m, i, i) > 1e-6f * trace) axes[n++] = i;
    if (n == 3) {
        f3_vec3 r0 = f3_cross(m.c1, m.c2), r1 = f3_cross(m.c2, m.c0), r2 = f3_cross(m.c0, m.c1);
        float det = f3_dot(m.c0, r0);
        if (det > 1e-12f * trace * trace * trace) {
            float s = 1.0f / det;
            inv.c0 = f3_scale(r0, s); /* rows of the inverse; it is symmetric, so they are its columns too */
            inv.c1 = f3_scale(r1, s);
            inv.c2 = f3_scale(r2, s);
            return inv;
        }
        for (int i = 0; i < 3; i++) *at(&inv, i, i) = 1.0f / *at(&m, i, i);
    } else if (n == 2) {
        int a = axes[0], c = axes[1];
        float kaa = *at(&m, a, a), kcc = *at(&m, c, c), kac = *at(&m, a, c);
        float det = kaa * kcc - kac * kac;
        if (det > 1e-6f * kaa * kcc) {
            *at(&inv, a, a) = kcc / det;
            *at(&inv, c, c) = kaa / det;
            *at(&inv, a, c) = *at(&inv, c, a) = -kac / det;
        } else {
            *at(&inv, a, a) = 1.0f / kaa;
            *at(&inv, c, c) = 1.0f / kcc;
        }
    } else if (n == 1) {
        *at(&inv, axes[0], axes[0]) = 1.0f / *at(&m, axes[0], axes[0]);
    }
    return inv;
}

/* how the relative velocity of the anchor points answers an impulse at them: K p = dv */
static f3_mat3 point_matrix(const f3_body *a, const f3_body *b, f3_vec3 ra, f3_vec3 rb)
{
    f3_mat3 k;
    f3_vec3 *col[3] = { &k.c0, &k.c1, &k.c2 };
    for (int i = 0; i < 3; i++) {
        f3_vec3 e = f3_v3(i == 0 ? 1.0f : 0.0f, i == 1 ? 1.0f : 0.0f, i == 2 ? 1.0f : 0.0f);
        f3_vec3 v = f3_scale(e, a->inv_mass + b->inv_mass);
        v = f3_add(v, f3_cross(f3_m3_mul(&a->inv_inertia_world, f3_cross(ra, e)), ra));
        v = f3_add(v, f3_cross(f3_m3_mul(&b->inv_inertia_world, f3_cross(rb, e)), rb));
        *col[i] = v;
    }
    return k;
}

static f3_vec3 clamp_length(f3_vec3 v, float max)
{
    float l2 = f3_len2(v);
    return l2 > max * max ? f3_scale(v, max / sqrtf(l2)) : v;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the axial row: about the axis (hinge), along it (slider) or along the line between the anchors (distance)     */
/* ------------------------------------------------------------------------------------------------------------ */

static float axial_velocity(const f3_joint *j, const f3_body *a, const f3_body *b)
{
    switch (j->type) {
    case F3_JOINT_HINGE: return f3_dot(f3_sub(b->angular_velocity, a->angular_velocity), j->axis);
    case F3_JOINT_SLIDER: return f3_dot(f3__relative_velocity(a, b, f3_add(j->ra, j->d), j->rb), j->axis);
    default: return f3_dot(f3__relative_velocity(a, b, j->ra, j->rb), j->axis);
    }
}

static void axial_apply(const f3_joint *j, f3_body *a, f3_body *b, float impulse)
{
    f3_vec3 p = f3_scale(j->axis, impulse);
    switch (j->type) {
    case F3_JOINT_HINGE: f3__apply_angular(a, b, p); break;
    /* a slider pushes a where b's anchor is now, which is d away from a's */
    case F3_JOINT_SLIDER: f3__apply(a, b, f3_add(j->ra, j->d), j->rb, p); break;
    default: f3__apply(a, b, j->ra, j->rb, p); break;
    }
}

/* a limit c away (c > 0 still free) may be reached in this substep and no more; one that is already passed is
   pushed back by the position pass */
static float limit_target(const f3_joint *j, float c) { return c > 0.0f ? -c * j->inv_h : 0.0f; }

static int has_axial_rod(const f3_joint *j)
{
    return j->type == F3_JOINT_DISTANCE && (j->spring_hz > 0.0f || !j->enable_limit);
}

/* the inverse of the 2x2 block of k in the plane of p0, p1 (symmetric: m[0] m[1] / m[1] m[2]) */
static void inverse_in_plane(const f3_mat3 *k, f3_vec3 p0, f3_vec3 p1, float m[3])
{
    f3_vec3 k0 = f3_m3_mul(k, p0), k1 = f3_m3_mul(k, p1);
    float k00 = f3_dot(p0, k0), k01 = f3_dot(p0, k1), k11 = f3_dot(p1, k1);
    float det = k00 * k11 - k01 * k01, tr = k00 + k11;
    if (det > 1e-6f * k00 * k11 && det > 0.0f) {
        m[0] = k11 / det;
        m[1] = -k01 / det;
        m[2] = k00 / det;
    } else if (tr > 0.0f) { /* rank 1 (locked axes): K / trace^2 is its pseudo-inverse */
        float s = 1.0f / (tr * tr);
        m[0] = k00 * s;
        m[1] = k01 * s;
        m[2] = k11 * s;
    } else {
        m[0] = m[1] = m[2] = 0.0f;
    }
}

static f3_mat3 turn_matrix(const f3_body *a, const f3_body *b)
{
    f3_mat3 k; /* how relative angular velocity answers an angular impulse */
    k.c0 = f3_add(a->inv_inertia_world.c0, b->inv_inertia_world.c0);
    k.c1 = f3_add(a->inv_inertia_world.c1, b->inv_inertia_world.c1);
    k.c2 = f3_add(a->inv_inertia_world.c2, b->inv_inertia_world.c2);
    return k;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* velocities                                                                                                   */
/* ------------------------------------------------------------------------------------------------------------ */

void f3__joint_prepare(f3_joint *j, f3_body *a, f3_body *b, float h)
{
    j->inv_h = 1.0f / h;
    j->ra = f3_rotate(a->orientation, j->local_anchor_a);
    j->rb = f3_rotate(b->orientation, j->local_anchor_b);
    j->d = f3_sub(f3_add(b->position, j->rb), f3_add(a->position, j->ra));
    j->value = value_at(j, a->position, a->orientation, b->position, b->orientation);
    if (!j->enable_motor || j->type == F3_JOINT_DISTANCE) j->motor_impulse = 0.0f;
    if (j->type == F3_JOINT_BALL && !j->enable_motor) j->angular_impulse = f3_v3_zero();
    if (!j->enable_limit) j->lower_impulse = j->upper_impulse = 0.0f;
    if (!has_axial_rod(j)) j->axial_impulse = 0.0f;

    f3_mat3 turn = turn_matrix(a, b);
    if (j->type == F3_JOINT_BALL || j->type == F3_JOINT_HINGE || j->type == F3_JOINT_FIXED) {
        f3_mat3 k = point_matrix(a, b, j->ra, j->rb);
        j->point_mass = inverse_psd(&k);
    }
    if (j->type == F3_JOINT_FIXED || j->type == F3_JOINT_SLIDER || (j->type == F3_JOINT_BALL && j->enable_motor))
        j->angular_mass = inverse_psd(&turn); /* a ball joint's: its friction */

    switch (j->type) {
    case F3_JOINT_HINGE: {
        j->axis = f3_rotate(a->orientation, j->local_axis_a);
        f3_basis(j->axis, &j->perp[0], &j->perp[1]);
        inverse_in_plane(&turn, j->perp[0], j->perp[1], j->perp_mass);
        float k = f3_dot(j->axis, f3_m3_mul(&turn, j->axis));
        j->axial_mass = k > 0.0f ? 1.0f / k : 0.0f;
        break;
    }
    case F3_JOINT_SLIDER: {
        j->axis = f3_rotate(a->orientation, j->local_axis_a);
        f3_basis(j->axis, &j->perp[0], &j->perp[1]);
        f3_vec3 ra = f3_add(j->ra, j->d);
        for (int i = 0; i < 2; i++) j->perp_mass[i] = f3__effective_mass(a, b, ra, j->rb, j->perp[i]);
        j->axial_mass = f3__effective_mass(a, b, ra, j->rb, j->axis);
        break;
    }
    case F3_JOINT_DISTANCE: {
        float len = j->value;
        j->axis = len > 1e-6f ? f3_scale(j->d, 1.0f / len) : f3_v3(0.0f, 1.0f, 0.0f);
        j->axial_mass = f3__effective_mass(a, b, j->ra, j->rb, j->axis);
        j->spring_gamma = 0.0f;
        j->spring_bias = 0.0f;
        if (j->spring_hz > 0.0f) {
            /* a soft constraint: the spring and damper of that frequency for the mass the joint moves */
            float omega = 2.0f * 3.14159265f * j->spring_hz;
            float stiffness = j->axial_mass * omega * omega, damping = 2.0f * j->axial_mass * j->spring_damping * omega;
            float g = h * (damping + h * stiffness);
            j->spring_gamma = g > 0.0f ? 1.0f / g : 0.0f;
            j->spring_bias = -(len - j->length) * h * stiffness * j->spring_gamma;
        }
        break;
    }
    default: break;
    }

    /* warm start with the impulses of the last substep */
    float axial = j->motor_impulse + j->lower_impulse - j->upper_impulse + j->axial_impulse;
    f3_vec3 perp = f3_add(f3_scale(j->perp[0], j->perp_impulse[0]), f3_scale(j->perp[1], j->perp_impulse[1]));
    switch (j->type) {
    case F3_JOINT_BALL:
    case F3_JOINT_FIXED:
        f3__apply(a, b, j->ra, j->rb, j->point_impulse);
        f3__apply_angular(a, b, j->angular_impulse);
        break;
    case F3_JOINT_HINGE:
        f3__apply(a, b, j->ra, j->rb, j->point_impulse);
        f3__apply_angular(a, b, f3_madd(perp, j->axis, axial));
        break;
    case F3_JOINT_SLIDER:
        f3__apply_angular(a, b, j->angular_impulse);
        f3__apply(a, b, f3_add(j->ra, j->d), j->rb, f3_madd(perp, j->axis, axial));
        break;
    case F3_JOINT_DISTANCE: f3__apply(a, b, j->ra, j->rb, f3_scale(j->axis, axial)); break;
    }
}

/*
 * The relative velocity the joint allows is set to exactly that, with no bias: errors in position are corrected in
 * the positions themselves (f3__joint_correct), so they never turn into speed. A heavy body on a chain of light
 * links, which the iterations cannot solve exactly, then only stretches the chain a little instead of gaining
 * energy from it.
 */
void f3__joint_solve(f3_joint *j, f3_body *a, f3_body *b)
{
    int axial = j->type == F3_JOINT_HINGE || j->type == F3_JOINT_SLIDER || j->type == F3_JOINT_DISTANCE;

    if (j->enable_motor && j->type == F3_JOINT_BALL) {
        /* friction: an angular impulse against the relative turning, up to max_motor_force N m */
        float max = j->max_motor_force / j->inv_h;
        f3_vec3 old = j->angular_impulse;
        f3_vec3 l = f3_sub(old, f3_m3_mul(&j->angular_mass, f3_sub(b->angular_velocity, a->angular_velocity)));
        j->angular_impulse = clamp_length(l, max);
        f3__apply_angular(a, b, f3_sub(j->angular_impulse, old));
    }

    if (j->enable_motor && (j->type == F3_JOINT_HINGE || j->type == F3_JOINT_SLIDER)) {
        float max = j->max_motor_force / j->inv_h, old = j->motor_impulse;
        float cdot = axial_velocity(j, a, b) - j->motor_speed;
        j->motor_impulse = f3_clampf(old - j->axial_mass * cdot, -max, max);
        axial_apply(j, a, b, j->motor_impulse - old);
    }

    if (has_axial_rod(j)) {
        float cdot = axial_velocity(j, a, b), impulse;
        if (j->spring_hz > 0.0f) {
            float mass = j->axial_mass > 0.0f ? 1.0f / (1.0f / j->axial_mass + j->spring_gamma) : 0.0f;
            impulse = -mass * (cdot - j->spring_bias + j->spring_gamma * j->axial_impulse);
        } else {
            impulse = -j->axial_mass * cdot;
        }
        j->axial_impulse += impulse;
        axial_apply(j, a, b, impulse);
    }

    if (axial && j->enable_limit) {
        float target = limit_target(j, j->value - j->lower), old = j->lower_impulse;
        j->lower_impulse = f3_maxf(old - j->axial_mass * (axial_velocity(j, a, b) - target), 0.0f);
        axial_apply(j, a, b, j->lower_impulse - old);

        target = limit_target(j, j->upper - j->value);
        old = j->upper_impulse;
        j->upper_impulse = f3_maxf(old - j->axial_mass * (-axial_velocity(j, a, b) - target), 0.0f);
        axial_apply(j, a, b, old - j->upper_impulse);
    }

    if (j->type == F3_JOINT_FIXED || j->type == F3_JOINT_SLIDER) {
        f3_vec3 l = f3_neg(f3_m3_mul(&j->angular_mass, f3_sub(b->angular_velocity, a->angular_velocity)));
        j->angular_impulse = f3_add(j->angular_impulse, l);
        f3__apply_angular(a, b, l);
    }

    if (j->type == F3_JOINT_HINGE) {
        f3_vec3 w = f3_sub(b->angular_velocity, a->angular_velocity);
        float c0 = f3_dot(w, j->perp[0]), c1 = f3_dot(w, j->perp[1]);
        float l0 = -(j->perp_mass[0] * c0 + j->perp_mass[1] * c1), l1 = -(j->perp_mass[1] * c0 + j->perp_mass[2] * c1);
        j->perp_impulse[0] += l0;
        j->perp_impulse[1] += l1;
        f3__apply_angular(a, b, f3_add(f3_scale(j->perp[0], l0), f3_scale(j->perp[1], l1)));
    }

    if (j->type == F3_JOINT_SLIDER) {
        f3_vec3 ra = f3_add(j->ra, j->d);
        for (int i = 0; i < 2; i++) {
            float l = -j->perp_mass[i] * f3_dot(f3__relative_velocity(a, b, ra, j->rb), j->perp[i]);
            j->perp_impulse[i] += l;
            f3__apply(a, b, ra, j->rb, f3_scale(j->perp[i], l));
        }
    }

    if (j->type == F3_JOINT_BALL || j->type == F3_JOINT_HINGE || j->type == F3_JOINT_FIXED) {
        f3_vec3 p = f3_neg(f3_m3_mul(&j->point_mass, f3__relative_velocity(a, b, j->ra, j->rb)));
        j->point_impulse = f3_add(j->point_impulse, p);
        f3__apply(a, b, j->ra, j->rb, p);
    }
}

/* the force and torque the joint put on b in this substep */
void f3__joint_finish(f3_joint *j)
{
    f3_vec3 f = f3_v3_zero(), t = f3_v3_zero();
    float axial = j->motor_impulse + j->lower_impulse - j->upper_impulse + j->axial_impulse;
    f3_vec3 perp = f3_add(f3_scale(j->perp[0], j->perp_impulse[0]), f3_scale(j->perp[1], j->perp_impulse[1]));
    switch (j->type) {
    case F3_JOINT_BALL:
    case F3_JOINT_FIXED: f = j->point_impulse; t = j->angular_impulse; break;
    case F3_JOINT_HINGE: f = j->point_impulse; t = f3_madd(perp, j->axis, axial); break;
    case F3_JOINT_SLIDER: f = f3_madd(perp, j->axis, axial); t = j->angular_impulse; break;
    case F3_JOINT_DISTANCE: f = f3_scale(j->axis, axial); break;
    }
    j->force = f3_scale(f, j->inv_h);
    j->torque = f3_scale(t, j->inv_h);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* positions                                                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

#define MAX_LINEAR_CORRECTION 0.2f   /* metres per pass: a joint pulled far apart comes back over a few steps */
#define MAX_ANGULAR_CORRECTION 0.14f /* radians (8 degrees) per pass */

/* a position impulse p on b at rb, -p on a at ra: moves and turns them, as an impulse would their velocities */
static void shift(f3_body *a, f3_body *b, f3_vec3 ra, f3_vec3 rb, f3_vec3 p)
{
    if (a->type == F3_DYNAMIC) {
        a->position = f3_madd(a->position, p, -a->inv_mass);
        a->orientation = f3_q_integrate(a->orientation, f3_neg(f3_m3_mul(&a->inv_inertia_world, f3_cross(ra, p))), 1.0f);
    }
    if (b->type == F3_DYNAMIC) {
        b->position = f3_madd(b->position, p, b->inv_mass);
        b->orientation = f3_q_integrate(b->orientation, f3_m3_mul(&b->inv_inertia_world, f3_cross(rb, p)), 1.0f);
    }
}

static void twist(f3_body *a, f3_body *b, f3_vec3 l)
{
    if (a->type == F3_DYNAMIC) a->orientation = f3_q_integrate(a->orientation, f3_neg(f3_m3_mul(&a->inv_inertia_world, l)), 1.0f);
    if (b->type == F3_DYNAMIC) b->orientation = f3_q_integrate(b->orientation, f3_m3_mul(&b->inv_inertia_world, l), 1.0f);
}

static void anchors(const f3_joint *j, const f3_body *a, const f3_body *b, f3_vec3 *ra, f3_vec3 *rb, f3_vec3 *d)
{
    *ra = f3_rotate(a->orientation, j->local_anchor_a);
    *rb = f3_rotate(b->orientation, j->local_anchor_b);
    *d = f3_sub(f3_add(b->position, *rb), f3_add(a->position, *ra));
}

/* how far value is outside lower..upper (negative below, positive above, 0 inside) */
static float outside(float value, float lower, float upper)
{
    return value < lower ? value - lower : value > upper ? value - upper : 0.0f;
}

/*
 * One pass of non-linear Gauss-Seidel: each error the joint has now (anchors apart, axes or orientations turned
 * away, a limit passed) is removed by moving and turning the two bodies, weighted by their inverse masses and
 * inertias the way an impulse would be. Velocities are not touched.
 */
void f3__joint_correct(f3_joint *j, f3_body *a, f3_body *b)
{
    f3_mat3 turn = turn_matrix(a, b);
    f3_vec3 ra, rb, d;

    /* turning first, then the anchor point that the turning moved */
    if (j->type == F3_JOINT_FIXED || j->type == F3_JOINT_SLIDER) {
        f3_quat e = rotation_error(j, a->orientation, b->orientation);
        f3_vec3 c = f3_rotate(a->orientation, f3_v3(2.0f * e.x, 2.0f * e.y, 2.0f * e.z));
        f3_mat3 m = inverse_psd(&turn);
        twist(a, b, f3_neg(f3_m3_mul(&m, clamp_length(c, MAX_ANGULAR_CORRECTION))));
    }
    if (j->type == F3_JOINT_HINGE) {
        f3_vec3 axis = f3_rotate(a->orientation, j->local_axis_a), p0, p1;
        f3_basis(axis, &p0, &p1);
        f3_vec3 lean = clamp_length(f3_cross(axis, f3_rotate(b->orientation, j->local_axis_b)), MAX_ANGULAR_CORRECTION);
        float m[3], c0 = f3_dot(lean, p0), c1 = f3_dot(lean, p1);
        inverse_in_plane(&turn, p0, p1, m);
        twist(a, b, f3_add(f3_scale(p0, -(m[0] * c0 + m[1] * c1)), f3_scale(p1, -(m[1] * c0 + m[2] * c1))));
        if (j->enable_limit) {
            float c = outside(value_at(j, a->position, a->orientation, b->position, b->orientation), j->lower, j->upper);
            float k = f3_dot(axis, f3_m3_mul(&turn, axis));
            if (c != 0.0f && k > 0.0f)
                twist(a, b, f3_scale(axis, -f3_clampf(c, -MAX_ANGULAR_CORRECTION, MAX_ANGULAR_CORRECTION) / k));
        }
    }

    anchors(j, a, b, &ra, &rb, &d);
    switch (j->type) {
    case F3_JOINT_BALL:
    case F3_JOINT_HINGE:
    case F3_JOINT_FIXED: {
        f3_mat3 k = point_matrix(a, b, ra, rb), m = inverse_psd(&k);
        shift(a, b, ra, rb, f3_neg(f3_m3_mul(&m, clamp_length(d, MAX_LINEAR_CORRECTION))));
        break;
    }
    case F3_JOINT_SLIDER: {
        f3_vec3 axis = f3_rotate(a->orientation, j->local_axis_a), perp[2];
        f3_basis(axis, &perp[0], &perp[1]);
        for (int i = 0; i < 3; i++) {
            if (i) anchors(j, a, b, &ra, &rb, &d);
            f3_vec3 dir = i < 2 ? perp[i] : axis;
            float c = f3_dot(d, dir);
            if (i == 2) c = j->enable_limit ? outside(c, j->lower, j->upper) : 0.0f;
            if (c == 0.0f) continue;
            f3_vec3 ra_d = f3_add(ra, d);
            float m = f3__effective_mass(a, b, ra_d, rb, dir);
            shift(a, b, ra_d, rb, f3_scale(dir, -m * f3_clampf(c, -MAX_LINEAR_CORRECTION, MAX_LINEAR_CORRECTION)));
        }
        break;
    }
    case F3_JOINT_DISTANCE: {
        float len = f3_len(d), c = 0.0f;
        if (len < 1e-6f) break;
        if (j->enable_limit) c = outside(len, j->lower, j->upper);
        else if (j->spring_hz <= 0.0f) c = len - j->length;
        if (c == 0.0f) break;
        f3_vec3 u = f3_scale(d, 1.0f / len);
        float m = f3__effective_mass(a, b, ra, rb, u);
        shift(a, b, ra, rb, f3_scale(u, -m * f3_clampf(c, -MAX_LINEAR_CORRECTION, MAX_LINEAR_CORRECTION)));
        break;
    }
    }
}
