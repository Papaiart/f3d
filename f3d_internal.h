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

#endif
