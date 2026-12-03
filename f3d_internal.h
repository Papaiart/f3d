/*
 * F3D physics engine - shared between the engine's own source files, not part of the API.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: BSD-2-Clause (see LICENSE)
 */
#ifndef F3D_INTERNAL_H
#define F3D_INTERNAL_H

#include "f3d.h"

typedef struct {
    f3_vec3 min, max;
    int first; /* leaf: first triangle; inner node: left child (the right one follows it) */
    int count; /* triangles in a leaf, 0 for an inner node */
} f3_bvh_node;

struct f3_mesh {
    f3_vec3 *vertices;
    int vertex_count;
    int *triangles;    /* 3 vertex indices per triangle, in BVH leaf order */
    f3_vec3 *normals;  /* unit face normal per triangle */
    int triangle_count;
    f3_bvh_node *nodes;
    int node_count;
    f3_vec3 bounds_min, bounds_max;
};

/* triangles whose bounds overlap the box (mesh space); returns how many were found, at most capacity are written */
int f3__mesh_query(const f3_mesh *mesh, f3_vec3 min, f3_vec3 max, int *out, int capacity);
/* nearest hit of a ray in mesh space, either side of the triangles */
int f3__mesh_raycast(const f3_mesh *mesh, f3_vec3 origin, f3_vec3 direction, float max_t, float *t, int *triangle,
                     f3_vec3 *normal);

typedef struct {
    f3_manifold *items;
    int count, capacity;
} f3_manifold_list;

f3_manifold *f3__manifold_push(f3_manifold_list *list);

/* Contacts between two bodies, a->shape.type <= b->shape.type, appended to out: one manifold for two primitives,
   one per touching triangle against a mesh. Normals point from a to b. scratch holds triangle indices. */
void f3__collide(const f3_body *a, const f3_body *b, float margin, f3_manifold_list *out, int *scratch,
                 int scratch_capacity);

/* world bounds of a body's shape */
void f3__shape_bounds(const f3_shape *shape, f3_vec3 position, f3_quat orientation, f3_vec3 *min, f3_vec3 *max);

/* ---- the solver's building blocks, shared by contacts and joints ------------------------------------------ */

/* 1 / the inverse mass two bodies have against an impulse along dir at ra, rb (0 when neither can move) */
F3_INLINE float f3__effective_mass(const f3_body *a, const f3_body *b, f3_vec3 ra, f3_vec3 rb, f3_vec3 dir)
{
    f3_vec3 ca = f3_cross(ra, dir), cb = f3_cross(rb, dir);
    float k = a->inv_mass + b->inv_mass + f3_dot(ca, f3_m3_mul(&a->inv_inertia_world, ca)) +
              f3_dot(cb, f3_m3_mul(&b->inv_inertia_world, cb));
    return k > 0.0f ? 1.0f / k : 0.0f;
}

/* p acts on b at rb, -p on a at ra; inverse masses of static and kinematic bodies are zero */
F3_INLINE void f3__apply(f3_body *a, f3_body *b, f3_vec3 ra, f3_vec3 rb, f3_vec3 p)
{
    a->linear_velocity = f3_madd(a->linear_velocity, p, -a->inv_mass);
    a->angular_velocity = f3_sub(a->angular_velocity, f3_m3_mul(&a->inv_inertia_world, f3_cross(ra, p)));
    b->linear_velocity = f3_madd(b->linear_velocity, p, b->inv_mass);
    b->angular_velocity = f3_add(b->angular_velocity, f3_m3_mul(&b->inv_inertia_world, f3_cross(rb, p)));
}

/* an angular impulse l on b, -l on a */
F3_INLINE void f3__apply_angular(f3_body *a, f3_body *b, f3_vec3 l)
{
    a->angular_velocity = f3_sub(a->angular_velocity, f3_m3_mul(&a->inv_inertia_world, l));
    b->angular_velocity = f3_add(b->angular_velocity, f3_m3_mul(&b->inv_inertia_world, l));
}

/* velocity of b's point at rb relative to a's point at ra */
F3_INLINE f3_vec3 f3__relative_velocity(const f3_body *a, const f3_body *b, f3_vec3 ra, f3_vec3 rb)
{
    f3_vec3 va = f3_add(a->linear_velocity, f3_cross(a->angular_velocity, ra));
    f3_vec3 vb = f3_add(b->linear_velocity, f3_cross(b->angular_velocity, rb));
    return f3_sub(vb, va);
}

/* joints (f3d_joint.c). a is never NULL here: a joint to the world gets a static body at the origin. */
void f3__joint_prepare(f3_joint *j, f3_body *a, f3_body *b, float h);
void f3__joint_solve(f3_joint *j, f3_body *a, f3_body *b);
void f3__joint_finish(f3_joint *j);
void f3__joint_correct(f3_joint *j, f3_body *a, f3_body *b); /* moves the bodies; their derived data is stale after */

/* vehicles (f3d_vehicle.c), while the chassis is awake: sense (the wheels' rays) before the islands are built, then
   prepare, solve with the contacts, finish */
void f3__vehicle_sense(f3_world *world, f3_vehicle *v);
void f3__vehicle_prepare(f3_vehicle *v, float h, const f3_world_def *d);
void f3__vehicle_solve(f3_vehicle *v, int use_bias);
void f3__vehicle_finish(f3_vehicle *v);
void f3__vehicle_forget(f3_vehicle *v, const f3_body *body); /* the body is going away: no wheel stands on it */

#endif
