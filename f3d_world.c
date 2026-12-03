/*
 * F3D physics engine - bodies, the world step (broad phase, contacts, solver, integration, sleeping) and ray casts.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: BSD-2-Clause (see LICENSE)
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L /* clock_gettime in C99, for timing the step */
#endif
#include "f3d_internal.h"

#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define PI_F 3.14159265f
#define SCRATCH_TRIANGLES 4096
#define MAX_LINEAR_SPEED 500.0f
#define MAX_ANGULAR_SPEED 100.0f

typedef struct { int a, b; } pair;

struct f3_world {
    f3_world_def def;
    f3_body *bodies;
    int capacity, body_count;
    int *order;              /* sweep and prune: body indices by aabb_min.x */
    pair *pairs;
    int pair_count, pair_capacity;
    f3_manifold_list manifolds, previous;
    int *hash;               /* previous manifolds by (a, b, sub), open addressing, -1 = empty */
    int hash_capacity;
    int *parent;             /* islands: union-find over body indices */
    float *island_sleep;
    int *island_awake;
    f3_joint *joints;
    int joint_capacity, joint_count;
    f3_body ground;          /* what a joint with no second body is joined to: static, at the origin */
    f3_vehicle *vehicles;
    int vehicle_capacity, vehicle_count;
    int scratch[SCRATCH_TRIANGLES];
    f3_world_stats stats;
};

/* ------------------------------------------------------------------------------------------------------------ */
/* shapes and defaults                                                                                          */
/* ------------------------------------------------------------------------------------------------------------ */

f3_shape f3_sphere(float radius)
{
    f3_shape s;
    memset(&s, 0, sizeof s);
    s.type = F3_SHAPE_SPHERE;
    s.radius = radius;
    return s;
}

f3_shape f3_capsule(float radius, float half_height)
{
    f3_shape s;
    memset(&s, 0, sizeof s);
    s.type = F3_SHAPE_CAPSULE;
    s.radius = radius;
    s.half_height = half_height;
    return s;
}

f3_shape f3_box(f3_vec3 half_extents)
{
    f3_shape s;
    memset(&s, 0, sizeof s);
    s.type = F3_SHAPE_BOX;
    s.half_extents = half_extents;
    return s;
}

f3_shape f3_mesh_shape(const f3_mesh *mesh)
{
    f3_shape s;
    memset(&s, 0, sizeof s);
    s.type = F3_SHAPE_MESH;
    s.mesh = mesh;
    return s;
}

f3_body_def f3_body_def_default(void)
{
    f3_body_def d;
    memset(&d, 0, sizeof d);
    d.type = F3_DYNAMIC;
    d.shape = f3_sphere(0.5f);
    d.orientation = f3_q_identity();
    d.density = 1000.0f;
    d.friction = 0.6f;
    d.restitution = 0.0f;
    d.linear_damping = 0.01f;
    d.angular_damping = 0.05f;
    d.gravity_scale = 1.0f;
    d.can_sleep = 1;
    return d;
}

f3_world_def f3_world_def_default(void)
{
    f3_world_def d;
    memset(&d, 0, sizeof d);
    d.gravity = f3_v3(0.0f, -9.81f, 0.0f);
    d.max_bodies = 1024;
    d.max_joints = 1024;
    d.max_vehicles = 16;
    d.substeps = 2;
    d.velocity_iterations = 8;
    d.relax_iterations = 3;
    d.joint_iterations = 4;
    d.contact_margin = 0.02f;
    d.baumgarte = 0.2f;
    d.linear_slop = 0.005f;
    d.max_correction_velocity = 3.0f;
    d.restitution_threshold = 1.0f;
    d.sleep_linear = 0.05f;
    d.sleep_angular = 0.08f;
    d.time_to_sleep = 0.5f;
    return d;
}

/* mass and principal moments for density 1 */
static int unit_mass(const f3_shape *s, float *mass, f3_vec3 *inertia)
{
    switch (s->type) {
    case F3_SHAPE_SPHERE: {
        float r = s->radius;
        if (r <= 0.0f) return 0;
        *mass = 4.0f / 3.0f * PI_F * r * r * r;
        float i = 0.4f * *mass * r * r;
        *inertia = f3_v3(i, i, i);
        return 1;
    }
    case F3_SHAPE_CAPSULE: {
        float r = s->radius, h = s->half_height;
        if (r <= 0.0f || h < 0.0f) return 0;
        float mc = PI_F * r * r * 2.0f * h;            /* the cylinder */
        float ms = 4.0f / 3.0f * PI_F * r * r * r;     /* both caps */
        float iy = mc * r * r * 0.5f + ms * 0.4f * r * r;
        float ix = mc * (r * r * 0.25f + (2.0f * h) * (2.0f * h) / 12.0f) + ms * (0.4f * r * r + h * h + 0.75f * h * r);
        *mass = mc + ms;
        *inertia = f3_v3(ix, iy, ix);
        return 1;
    }
    case F3_SHAPE_BOX: {
        f3_vec3 e = s->half_extents;
        if (e.x <= 0.0f || e.y <= 0.0f || e.z <= 0.0f) return 0;
        *mass = 8.0f * e.x * e.y * e.z;
        *inertia = f3_v3(*mass / 3.0f * (e.y * e.y + e.z * e.z), *mass / 3.0f * (e.x * e.x + e.z * e.z),
                         *mass / 3.0f * (e.x * e.x + e.y * e.y));
        return 1;
    }
    case F3_SHAPE_MESH:
        if (!s->mesh) return 0;
        *mass = 0.0f;
        *inertia = f3_v3_zero();
        return 1;
    }
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* bodies                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

static float *m3_at(f3_mat3 *m, int row, int col)
{
    f3_vec3 *c = col == 0 ? &m->c0 : col == 1 ? &m->c1 : &m->c2;
    return row == 0 ? &c->x : row == 1 ? &c->y : &c->z;
}

/*
 * The inverse inertia of a body that can only turn about the free world axes: the world inertia tensor cut down
 * to the free rows and columns and inverted there, zero along the locked axes. (Cutting down the inverse instead
 * would be wrong for a tilted body whose free axes are not principal axes.)
 */
static f3_mat3 locked_inverse_inertia(const f3_mat3 *r, f3_vec3 inertia_local, int lock)
{
    f3_mat3 inertia = f3_m3_rotate_diagonal(r, inertia_local), inv;
    memset(&inv, 0, sizeof inv);
    int free_axes[3], n = 0;
    for (int i = 0; i < 3; i++)
        if (!(lock & (1 << i))) free_axes[n++] = i;
    if (n == 1) {
        int a = free_axes[0];
        *m3_at(&inv, a, a) = 1.0f / *m3_at(&inertia, a, a);
    } else if (n == 2) {
        int a = free_axes[0], c = free_axes[1];
        float iaa = *m3_at(&inertia, a, a), icc = *m3_at(&inertia, c, c), iac = *m3_at(&inertia, a, c);
        float det = iaa * icc - iac * iac; /* > 0: a principal minor of a positive definite tensor */
        *m3_at(&inv, a, a) = icc / det;
        *m3_at(&inv, c, c) = iaa / det;
        *m3_at(&inv, a, c) = *m3_at(&inv, c, a) = -iac / det;
    }
    return inv;
}

static f3_vec3 lock_angular(const f3_body *b, f3_vec3 w)
{
    if (b->type != F3_DYNAMIC) return w;
    if (b->lock_rotation & F3_LOCK_ROTATION_X) w.x = 0.0f;
    if (b->lock_rotation & F3_LOCK_ROTATION_Y) w.y = 0.0f;
    if (b->lock_rotation & F3_LOCK_ROTATION_Z) w.z = 0.0f;
    return w;
}

static void update_derived(f3_body *b)
{
    b->orientation = f3_q_normalize(b->orientation);
    f3__shape_bounds(&b->shape, b->position, b->orientation, &b->aabb_min, &b->aabb_max);
    if (b->type == F3_DYNAMIC) {
        f3_mat3 r = f3_q_to_mat3(b->orientation);
        if (b->lock_rotation & F3_LOCK_ROTATION)
            b->inv_inertia_world = locked_inverse_inertia(&r, b->inertia_local, b->lock_rotation);
        else
            b->inv_inertia_world = f3_m3_rotate_diagonal(&r, b->inv_inertia_local);
    } else {
        memset(&b->inv_inertia_world, 0, sizeof b->inv_inertia_world);
    }
}

void f3_body_wake(f3_body *body)
{
    if (body->type == F3_STATIC) return;
    body->awake = 1;
    body->sleep_time = 0.0f;
}

void f3_body_set_transform(f3_body *body, f3_vec3 position, f3_quat orientation)
{
    body->position = position;
    body->orientation = orientation;
    update_derived(body);
    f3_body_wake(body);
}

void f3_body_set_velocity(f3_body *body, f3_vec3 linear, f3_vec3 angular)
{
    if (body->type == F3_STATIC) return;
    body->linear_velocity = linear;
    body->angular_velocity = lock_angular(body, angular);
    f3_body_wake(body);
}

void f3_body_set_rotation_lock(f3_body *body, int lock_rotation)
{
    body->lock_rotation = lock_rotation & F3_LOCK_ROTATION;
    if (body->type != F3_DYNAMIC) return;
    body->angular_velocity = lock_angular(body, body->angular_velocity);
    update_derived(body);
    f3_body_wake(body);
}

void f3_body_apply_force(f3_body *body, f3_vec3 force, f3_vec3 world_point)
{
    if (body->type != F3_DYNAMIC) return;
    body->force = f3_add(body->force, force);
    body->torque = f3_add(body->torque, f3_cross(f3_sub(world_point, body->position), force));
    f3_body_wake(body);
}

void f3_body_apply_impulse(f3_body *body, f3_vec3 impulse, f3_vec3 world_point)
{
    if (body->type != F3_DYNAMIC) return;
    body->linear_velocity = f3_madd(body->linear_velocity, impulse, body->inv_mass);
    f3_vec3 t = f3_cross(f3_sub(world_point, body->position), impulse);
    body->angular_velocity = f3_add(body->angular_velocity, f3_m3_mul(&body->inv_inertia_world, t));
    f3_body_wake(body);
}

f3_vec3 f3_body_point_velocity(const f3_body *body, f3_vec3 world_point)
{
    return f3_add(body->linear_velocity, f3_cross(body->angular_velocity, f3_sub(world_point, body->position)));
}

f3_vec3 f3_body_to_world(const f3_body *body, f3_vec3 local_point)
{
    return f3_add(body->position, f3_rotate(body->orientation, local_point));
}

f3_vec3 f3_body_to_local(const f3_body *body, f3_vec3 world_point)
{
    return f3_unrotate(body->orientation, f3_sub(world_point, body->position));
}

/* ------------------------------------------------------------------------------------------------------------ */
/* world                                                                                                        */
/* ------------------------------------------------------------------------------------------------------------ */

f3_manifold *f3__manifold_push(f3_manifold_list *list)
{
    if (list->count == list->capacity) {
        int capacity = list->capacity ? list->capacity * 2 : 256;
        f3_manifold *items = (f3_manifold *)realloc(list->items, sizeof *items * (size_t)capacity);
        if (!items) return NULL;
        list->items = items;
        list->capacity = capacity;
    }
    return &list->items[list->count++];
}

f3_world *f3_world_create(const f3_world_def *def)
{
    f3_world_def d = def ? *def : f3_world_def_default();
    if (d.max_bodies <= 0) return NULL;
    if (d.substeps < 1) d.substeps = 1;
    if (d.velocity_iterations < 1) d.velocity_iterations = 1;
    f3_world *w = (f3_world *)calloc(1, sizeof *w);
    if (!w) return NULL;
    w->def = d;
    w->capacity = d.max_bodies;
    w->bodies = (f3_body *)calloc((size_t)w->capacity, sizeof *w->bodies);
    w->order = (int *)malloc(sizeof *w->order * (size_t)w->capacity);
    w->parent = (int *)malloc(sizeof *w->parent * (size_t)w->capacity);
    w->island_sleep = (float *)malloc(sizeof *w->island_sleep * (size_t)w->capacity);
    w->island_awake = (int *)malloc(sizeof *w->island_awake * (size_t)w->capacity);
    w->joint_capacity = d.max_joints > 0 ? d.max_joints : 0;
    w->joints = (f3_joint *)calloc((size_t)(w->joint_capacity > 0 ? w->joint_capacity : 1), sizeof *w->joints);
    w->vehicle_capacity = d.max_vehicles > 0 ? d.max_vehicles : 0;
    w->vehicles = (f3_vehicle *)calloc((size_t)(w->vehicle_capacity > 0 ? w->vehicle_capacity : 1), sizeof *w->vehicles);
    if (!w->bodies || !w->order || !w->parent || !w->island_sleep || !w->island_awake || !w->joints || !w->vehicles) {
        f3_world_destroy(w);
        return NULL;
    }
    w->ground.type = F3_STATIC;
    w->ground.orientation = f3_q_identity();
    w->ground.index = -1;
    w->ground.joint_list = -1;
    return w;
}

void f3_world_destroy(f3_world *world)
{
    if (!world) return;
    free(world->bodies);
    free(world->order);
    free(world->pairs);
    free(world->manifolds.items);
    free(world->previous.items);
    free(world->hash);
    free(world->parent);
    free(world->island_sleep);
    free(world->island_awake);
    free(world->joints);
    free(world->vehicles);
    free(world);
}

f3_body *f3_world_create_body(f3_world *world, const f3_body_def *def)
{
    float mass;
    f3_vec3 inertia;
    if (!unit_mass(&def->shape, &mass, &inertia)) return NULL;
    if (def->shape.type == F3_SHAPE_MESH && def->type == F3_DYNAMIC) return NULL;
    int slot = -1;
    for (int i = 0; i < world->capacity; i++)
        if (!world->bodies[i].in_use) { slot = i; break; }
    if (slot < 0) return NULL;

    f3_body *b = &world->bodies[slot];
    memset(b, 0, sizeof *b);
    b->type = def->type;
    b->shape = def->shape;
    b->position = def->position;
    b->orientation = def->orientation;
    b->friction = def->friction;
    b->restitution = def->restitution;
    b->linear_damping = def->linear_damping;
    b->angular_damping = def->angular_damping;
    b->rolling_resistance = def->rolling_resistance;
    b->gravity_scale = def->gravity_scale;
    b->lock_rotation = def->lock_rotation & F3_LOCK_ROTATION;
    b->can_sleep = def->can_sleep;
    b->user = def->user;
    b->index = slot;
    b->in_use = 1;
    b->joint_list = -1;
    if (def->type == F3_DYNAMIC) {
        float density = def->density > 0.0f ? def->density : 1.0f;
        b->mass = mass * density;
        b->inv_mass = 1.0f / b->mass;
        b->inertia_local = f3_scale(inertia, density);
        b->inv_inertia_local = f3_v3(1.0f / b->inertia_local.x, 1.0f / b->inertia_local.y, 1.0f / b->inertia_local.z);
    }
    if (def->type != F3_STATIC) {
        b->linear_velocity = def->linear_velocity;
        b->angular_velocity = lock_angular(b, def->angular_velocity);
        b->awake = 1;
    }
    update_derived(b);
    world->body_count++;
    return b;
}

static int bounds_touch(const f3_body *a, const f3_body *b, float margin)
{
    return a->aabb_min.x <= b->aabb_max.x + margin && a->aabb_max.x + margin >= b->aabb_min.x &&
           a->aabb_min.y <= b->aabb_max.y + margin && a->aabb_max.y + margin >= b->aabb_min.y &&
           a->aabb_min.z <= b->aabb_max.z + margin && a->aabb_max.z + margin >= b->aabb_min.z;
}

void f3_world_destroy_body(f3_world *world, f3_body *body)
{
    if (!body || !body->in_use) return;
    while (body->joint_list >= 0) f3_world_destroy_joint(world, &world->joints[body->joint_list]);
    for (int i = 0; i < world->vehicle_capacity; i++) {
        f3_vehicle *v = &world->vehicles[i];
        if (!v->in_use) continue;
        if (v->chassis == body) f3_world_destroy_vehicle(world, v);
        else f3__vehicle_forget(v, body);
    }
    /* whatever rested on it must fall */
    for (int i = 0; i < world->capacity; i++) {
        f3_body *o = &world->bodies[i];
        if (o->in_use && o != body && o->type == F3_DYNAMIC && bounds_touch(o, body, world->def.contact_margin))
            f3_body_wake(o);
    }
    for (int i = 0; i < world->previous.count; i++) {
        f3_manifold *m = &world->previous.items[i];
        if (m->a == body || m->b == body) m->a = m->b = NULL;
    }
    world->manifolds.count = 0; /* they may point at it */
    body->in_use = 0;
    world->body_count--;
}

void f3_world_clear(f3_world *world)
{
    for (int i = 0; i < world->capacity; i++) world->bodies[i].in_use = 0;
    for (int i = 0; i < world->joint_capacity; i++) world->joints[i].in_use = 0;
    for (int i = 0; i < world->vehicle_capacity; i++) world->vehicles[i].in_use = 0;
    world->body_count = 0;
    world->joint_count = 0;
    world->vehicle_count = 0;
    world->manifolds.count = 0;
    world->previous.count = 0;
}

int f3_world_body_capacity(const f3_world *world) { return world->capacity; }

f3_body *f3_world_body(f3_world *world, int index)
{
    if (index < 0 || index >= world->capacity || !world->bodies[index].in_use) return NULL;
    return &world->bodies[index];
}

const f3_manifold *f3_world_manifolds(const f3_world *world, int *count)
{
    *count = world->manifolds.count;
    return world->manifolds.items;
}

f3_world_stats f3_world_get_stats(const f3_world *world) { return world->stats; }

/* ------------------------------------------------------------------------------------------------------------ */
/* joints (the solver is in f3d_joint.c)                                                                        */
/* ------------------------------------------------------------------------------------------------------------ */

f3_joint *f3_world_create_joint(f3_world *world, const f3_joint_def *def)
{
    f3_body *a = def->a, *b = def->b;
    if (!b || !b->in_use || a == b || (a && !a->in_use)) return NULL;
    if (b->type != F3_DYNAMIC && (!a || a->type != F3_DYNAMIC)) return NULL;
    if ((int)def->type < F3_JOINT_BALL || (int)def->type > F3_JOINT_DISTANCE) return NULL;
    if (def->enable_limit && def->lower > def->upper) return NULL;
    f3_vec3 axis = def->axis;
    if (def->type == F3_JOINT_HINGE || def->type == F3_JOINT_SLIDER) {
        if (f3_len2(axis) < 1e-12f) return NULL;
        axis = f3_normalize(axis);
    }
    int slot = -1;
    for (int i = 0; i < world->joint_capacity; i++)
        if (!world->joints[i].in_use) { slot = i; break; }
    if (slot < 0) return NULL;

    const f3_body *aa = a ? a : &world->ground;
    f3_vec3 anchor_b = def->type == F3_JOINT_DISTANCE ? def->anchor_b : def->anchor;
    f3_joint *j = &world->joints[slot];
    memset(j, 0, sizeof *j);
    j->type = def->type;
    j->a = a;
    j->b = b;
    j->local_anchor_a = f3_body_to_local(aa, def->anchor);
    j->local_anchor_b = f3_body_to_local(b, anchor_b);
    j->local_axis_a = f3_unrotate(aa->orientation, axis);
    j->local_axis_b = f3_unrotate(b->orientation, axis);
    j->reference = f3_q_normalize(f3_q_mul(f3_q_conj(aa->orientation), b->orientation));
    j->enable_limit = def->enable_limit;
    j->lower = def->lower;
    j->upper = def->upper;
    j->enable_motor = def->enable_motor;
    j->motor_speed = def->motor_speed;
    j->max_motor_force = f3_maxf(def->max_motor_force, 0.0f);
    j->length = def->length > 0.0f ? def->length : f3_len(f3_sub(anchor_b, def->anchor));
    j->spring_hz = f3_maxf(def->spring_hz, 0.0f);
    j->spring_damping = f3_maxf(def->spring_damping, 0.0f);
    j->collide_connected = def->collide_connected;
    j->user = def->user;
    j->index = slot;
    j->in_use = 1;
    j->next_b = b->joint_list;
    b->joint_list = slot;
    j->next_a = -1;
    if (a) {
        j->next_a = a->joint_list;
        a->joint_list = slot;
    }
    world->joint_count++;
    f3_joint_wake(j);
    return j;
}

static void unlink_joint(f3_world *w, f3_body *body, int index)
{
    int *link = &body->joint_list;
    while (*link >= 0) {
        f3_joint *o = &w->joints[*link];
        int *next = o->b == body ? &o->next_b : &o->next_a;
        if (*link == index) {
            *link = *next;
            return;
        }
        link = next;
    }
}

void f3_world_destroy_joint(f3_world *world, f3_joint *joint)
{
    if (!joint || !joint->in_use) return;
    f3_joint_wake(joint);
    if (joint->a) unlink_joint(world, joint->a, joint->index);
    unlink_joint(world, joint->b, joint->index);
    joint->in_use = 0;
    world->joint_count--;
}

int f3_world_joint_capacity(const f3_world *world) { return world->joint_capacity; }

f3_joint *f3_world_joint(f3_world *world, int index)
{
    if (index < 0 || index >= world->joint_capacity || !world->joints[index].in_use) return NULL;
    return &world->joints[index];
}

/* ------------------------------------------------------------------------------------------------------------ */
/* vehicles (the solver is in f3d_vehicle.c)                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

f3_vehicle *f3_world_create_vehicle(f3_world *world, const f3_vehicle_def *def)
{
    f3_body *c = def->chassis;
    if (!c || !c->in_use || c->type != F3_DYNAMIC) return NULL;
    if (def->wheel_count < 1 || def->wheel_count > F3_MAX_WHEELS) return NULL;
    for (int i = 0; i < def->wheel_count; i++)
        if (!(def->wheels[i].radius > 0.0f)) return NULL;
    if (f3_len2(def->up) < 1e-12f) return NULL;
    f3_vec3 up = f3_normalize(def->up);
    f3_vec3 forward = f3_madd(def->forward, up, -f3_dot(def->forward, up));
    if (f3_len2(forward) < 1e-12f) return NULL;
    int slot = -1;
    for (int i = 0; i < world->vehicle_capacity; i++)
        if (!world->vehicles[i].in_use) { slot = i; break; }
    if (slot < 0) return NULL;

    f3_vehicle *v = &world->vehicles[slot];
    memset(v, 0, sizeof *v);
    v->chassis = c;
    v->up = up;
    v->forward = f3_normalize(forward);
    v->wheel_count = def->wheel_count;
    for (int i = 0; i < def->wheel_count; i++) {
        const f3_wheel_def *wd = &def->wheels[i];
        f3_wheel *w = &v->wheels[i];
        w->position = wd->position;
        w->radius = wd->radius;
        w->rest_length = wd->rest_length;
        w->stiffness = wd->stiffness;
        w->damping = wd->damping;
        w->friction = wd->friction;
        w->cornering_stiffness = wd->cornering_stiffness;
        w->inertia = wd->inertia;
        w->suspension_length = f3_maxf(wd->rest_length, 0.0f);
    }
    v->user = def->user;
    v->index = slot;
    v->in_use = 1;
    world->vehicle_count++;
    f3_body_wake(c);
    return v;
}

void f3_world_destroy_vehicle(f3_world *world, f3_vehicle *vehicle)
{
    if (!vehicle || !vehicle->in_use) return;
    f3_body_wake(vehicle->chassis); /* it falls onto its chassis */
    vehicle->in_use = 0;
    world->vehicle_count--;
}

int f3_world_vehicle_capacity(const f3_world *world) { return world->vehicle_capacity; }

f3_vehicle *f3_world_vehicle(f3_world *world, int index)
{
    if (index < 0 || index >= world->vehicle_capacity || !world->vehicles[index].in_use) return NULL;
    return &world->vehicles[index];
}

static int vehicle_awake(const f3_vehicle *v) { return v->in_use && v->chassis->awake; }

/* a joint between them that keeps them from colliding */
static int joined(const f3_world *w, const f3_body *a, const f3_body *b)
{
    for (int i = a->joint_list; i >= 0;) {
        const f3_joint *j = &w->joints[i];
        if (!j->collide_connected && (j->a == b || j->b == b)) return 1;
        i = j->b == a ? j->next_b : j->next_a;
    }
    return 0;
}

static f3_body *joint_a(f3_world *w, f3_joint *j) { return j->a ? j->a : &w->ground; }

/* solved while either body is awake; islands make both sleep or wake together */
static int joint_awake(const f3_joint *j)
{
    return (j->b->type == F3_DYNAMIC && j->b->awake) || (j->a && j->a->type == F3_DYNAMIC && j->a->awake);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* broad phase                                                                                                  */
/* ------------------------------------------------------------------------------------------------------------ */

static int moving(const f3_body *b)
{
    if (b->type == F3_DYNAMIC) return b->awake;
    if (b->type == F3_KINEMATIC) return f3_len2(b->linear_velocity) > 0.0f || f3_len2(b->angular_velocity) > 0.0f;
    return 0;
}

static f3_body *sort_bodies; /* the comparison needs them; the step is not re-entrant per process anyway */

static int by_min_x(const void *x, const void *y)
{
    float a = sort_bodies[*(const int *)x].aabb_min.x, b = sort_bodies[*(const int *)y].aabb_min.x;
    return a < b ? -1 : a > b ? 1 : *(const int *)x - *(const int *)y;
}

static void add_pair(f3_world *w, int a, int b)
{
    if (w->pair_count == w->pair_capacity) {
        int capacity = w->pair_capacity ? w->pair_capacity * 2 : 256;
        pair *p = (pair *)realloc(w->pairs, sizeof *p * (size_t)capacity);
        if (!p) return;
        w->pairs = p;
        w->pair_capacity = capacity;
    }
    w->pairs[w->pair_count].a = a;
    w->pairs[w->pair_count].b = b;
    w->pair_count++;
}

/* the distance a body can cover in one substep, from its speed and how far its surface is from its centre */
static float speculative_distance(const f3_body *b, float h)
{
    if (b->type == F3_STATIC || (b->type == F3_DYNAMIC && !b->awake)) return 0.0f;
    float reach = 0.0f;
    switch (b->shape.type) {
    case F3_SHAPE_SPHERE: reach = b->shape.radius; break;
    case F3_SHAPE_CAPSULE: reach = b->shape.radius + b->shape.half_height; break;
    case F3_SHAPE_BOX: reach = f3_len(b->shape.half_extents); break;
    case F3_SHAPE_MESH: reach = f3_len(f3_sub(b->aabb_max, b->aabb_min)) * 0.5f; break;
    }
    return h * (f3_len(b->linear_velocity) + f3_len(b->angular_velocity) * reach);
}

static void find_pairs(f3_world *w, float h)
{
    int n = 0;
    float most = 0.0f;
    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        if (!b->in_use) continue;
        w->order[n++] = i;
        b->speculative = speculative_distance(b, h);
        if (b->speculative > most) most = b->speculative;
    }
    sort_bodies = w->bodies;
    qsort(w->order, (size_t)n, sizeof *w->order, by_min_x);
    w->pair_count = 0;
    for (int i = 0; i < n; i++) {
        f3_body *a = &w->bodies[w->order[i]];
        float reach = w->def.contact_margin + a->speculative + most;
        for (int j = i + 1; j < n; j++) {
            f3_body *b = &w->bodies[w->order[j]];
            if (b->aabb_min.x > a->aabb_max.x + reach) break;
            if (a->type != F3_DYNAMIC && b->type != F3_DYNAMIC) continue;
            if (!moving(a) && !moving(b)) continue;
            if (!bounds_touch(a, b, w->def.contact_margin + a->speculative + b->speculative)) continue;
            if (a->joint_list >= 0 && b->joint_list >= 0 && joined(w, a, b)) continue;
            if (a->shape.type <= b->shape.type) add_pair(w, a->index, b->index);
            else add_pair(w, b->index, a->index);
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* contact persistence: impulses carried over from the last step warm start the solver                          */
/* ------------------------------------------------------------------------------------------------------------ */

static unsigned key_hash(int a, int b, int sub)
{
    unsigned h = (unsigned)a * 73856093u ^ (unsigned)b * 19349663u ^ (unsigned)sub * 83492791u;
    return h ^ (h >> 15);
}

static void build_hash(f3_world *w)
{
    int need = 16;
    while (need < w->previous.count * 2) need *= 2;
    if (need > w->hash_capacity) {
        int *h = (int *)realloc(w->hash, sizeof *h * (size_t)need);
        if (!h) { w->previous.count = 0; return; }
        w->hash = h;
        w->hash_capacity = need;
    }
    for (int i = 0; i < w->hash_capacity; i++) w->hash[i] = -1;
    unsigned mask = (unsigned)w->hash_capacity - 1;
    for (int i = 0; i < w->previous.count; i++) {
        const f3_manifold *m = &w->previous.items[i];
        if (!m->a) continue;
        unsigned k = key_hash(m->a->index, m->b->index, m->sub) & mask;
        while (w->hash[k] >= 0) k = (k + 1) & mask;
        w->hash[k] = i;
    }
}

static const f3_manifold *find_previous(const f3_world *w, const f3_manifold *m)
{
    if (!w->hash_capacity || !w->previous.count) return NULL;
    unsigned mask = (unsigned)w->hash_capacity - 1;
    unsigned k = key_hash(m->a->index, m->b->index, m->sub) & mask;
    while (w->hash[k] >= 0) {
        const f3_manifold *o = &w->previous.items[w->hash[k]];
        if (o->a == m->a && o->b == m->b && o->sub == m->sub) return o;
        k = (k + 1) & mask;
    }
    return NULL;
}

static void warm_start_from(f3_manifold *m, const f3_manifold *old)
{
    const float match = 0.02f * 0.02f;
    for (int i = 0; i < m->count; i++) {
        f3_contact *c = &m->points[i];
        for (int j = 0; j < old->count; j++) {
            const f3_contact *o = &old->points[j];
            if (f3_len2(f3_sub(c->local_a, o->local_a)) < match && f3_len2(f3_sub(c->local_b, o->local_b)) < match) {
                c->normal_impulse = o->normal_impulse;
                /* friction as a world vector, re-projected onto this step's tangents */
                f3_vec3 f = f3_add(f3_scale(old->tangent[0], o->tangent_impulse[0]), f3_scale(old->tangent[1], o->tangent_impulse[1]));
                c->tangent_impulse[0] = f3_dot(f, m->tangent[0]);
                c->tangent_impulse[1] = f3_dot(f, m->tangent[1]);
                break;
            }
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* islands                                                                                                      */
/* ------------------------------------------------------------------------------------------------------------ */

static int find_root(int *parent, int i)
{
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

static void build_islands(f3_world *w)
{
    for (int i = 0; i < w->capacity; i++) w->parent[i] = i;
    for (int i = 0; i < w->manifolds.count; i++) {
        const f3_manifold *m = &w->manifolds.items[i];
        if (m->a->type != F3_DYNAMIC || m->b->type != F3_DYNAMIC) continue;
        int ra = find_root(w->parent, m->a->index), rb = find_root(w->parent, m->b->index);
        if (ra != rb) w->parent[ra] = rb;
    }
    for (int i = 0; i < w->joint_capacity; i++) {
        const f3_joint *j = &w->joints[i];
        if (!j->in_use || !j->a || j->a->type != F3_DYNAMIC || j->b->type != F3_DYNAMIC) continue;
        int ra = find_root(w->parent, j->a->index), rb = find_root(w->parent, j->b->index);
        if (ra != rb) w->parent[ra] = rb;
    }
    for (int i = 0; i < w->vehicle_capacity; i++) {
        const f3_vehicle *v = &w->vehicles[i];
        if (!v->in_use) continue;
        for (int k = 0; k < v->wheel_count; k++) {
            const f3_body *g = v->wheels[k].contact ? v->wheels[k].ground : NULL;
            if (!g || g->type != F3_DYNAMIC) continue;
            int ra = find_root(w->parent, v->chassis->index), rb = find_root(w->parent, g->index);
            if (ra != rb) w->parent[ra] = rb;
        }
    }
    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        b->island = b->in_use ? find_root(w->parent, i) : -1;
    }
}

/* a sleeping body touched by something awake (or a moving kinematic body) wakes up with its whole island */
static void wake_islands(f3_world *w)
{
    for (int i = 0; i < w->capacity; i++) w->island_awake[i] = 0;
    for (int i = 0; i < w->capacity; i++) {
        const f3_body *b = &w->bodies[i];
        if (b->in_use && b->type == F3_DYNAMIC && b->awake) w->island_awake[b->island] = 1;
    }
    for (int i = 0; i < w->manifolds.count; i++) {
        const f3_manifold *m = &w->manifolds.items[i];
        const f3_body *k = m->a->type == F3_KINEMATIC ? m->a : m->b->type == F3_KINEMATIC ? m->b : NULL;
        const f3_body *d = k == m->a ? m->b : m->a;
        if (k && d->type == F3_DYNAMIC && moving(k)) w->island_awake[d->island] = 2;
    }
    for (int i = 0; i < w->joint_capacity; i++) {
        const f3_joint *j = &w->joints[i];
        if (!j->in_use || !j->a) continue;
        const f3_body *k = j->a->type == F3_KINEMATIC ? j->a : j->b->type == F3_KINEMATIC ? j->b : NULL;
        const f3_body *d = k == j->a ? j->b : j->a;
        if (k && d->type == F3_DYNAMIC && moving(k)) w->island_awake[d->island] = 2;
    }
    for (int i = 0; i < w->vehicle_capacity; i++) {
        f3_vehicle *v = &w->vehicles[i];
        if (!v->in_use) continue;
        for (int k = 0; k < v->wheel_count; k++) {
            f3_wheel *wh = &v->wheels[k];
            float input[3] = { wh->steering, wh->drive_torque, wh->brake_torque };
            if (memcmp(input, wh->last_input, sizeof input) && !w->island_awake[v->chassis->island])
                w->island_awake[v->chassis->island] = 1; /* the inputs changed */
            memcpy(wh->last_input, input, sizeof input);
            if (wh->drive_torque != 0.0f) w->island_awake[v->chassis->island] = 2; /* driven: stays awake */
            if (wh->contact && wh->ground->type == F3_KINEMATIC && moving(wh->ground))
                w->island_awake[v->chassis->island] = 2;
        }
    }
    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != F3_DYNAMIC) continue;
        int state = w->island_awake[b->island];
        if (state && !b->awake) f3_body_wake(b);
        if (state == 2) b->sleep_time = 0.0f; /* carried by a moving kinematic body: stays awake */
    }
}

static void sleep_islands(f3_world *w)
{
    for (int i = 0; i < w->capacity; i++) w->island_sleep[i] = FLT_MAX;
    for (int i = 0; i < w->capacity; i++) {
        const f3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != F3_DYNAMIC) continue;
        float s = b->can_sleep ? b->sleep_time : 0.0f;
        if (s < w->island_sleep[b->island]) w->island_sleep[b->island] = s;
    }
    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != F3_DYNAMIC || !b->awake) continue;
        if (w->island_sleep[b->island] >= w->def.time_to_sleep) {
            b->awake = 0;
            b->linear_velocity = b->angular_velocity = f3_v3_zero();
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* solver                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

static void prepare_contacts(f3_world *w, float h)
{
    const f3_world_def *d = &w->def;
    for (int i = 0; i < w->manifolds.count; i++) {
        f3_manifold *m = &w->manifolds.items[i];
        f3_body *a = m->a, *b = m->b;
        for (int k = 0; k < m->count; k++) {
            f3_contact *c = &m->points[k];
            c->ra = f3_sub(c->point, a->position);
            c->rb = f3_sub(c->point, b->position);
            c->normal_mass = f3__effective_mass(a, b, c->ra, c->rb, m->normal);
            c->tangent_mass[0] = f3__effective_mass(a, b, c->ra, c->rb, m->tangent[0]);
            c->tangent_mass[1] = f3__effective_mass(a, b, c->ra, c->rb, m->tangent[1]);
            if (c->depth > 0.0f)
                c->bias = f3_minf(d->baumgarte / h * f3_maxf(c->depth - d->linear_slop, 0.0f), d->max_correction_velocity);
            else
                c->bias = c->depth / h; /* speculative: may close the gap, no more */
            float vn = f3_dot(f3__relative_velocity(a, b, c->ra, c->rb), m->normal);
            c->restitution_bias = 0.0f;
            if (vn < -d->restitution_threshold && c->depth - vn * h >= 0.0f) c->restitution_bias = -m->restitution * vn;
            /* warm start */
            f3_vec3 p = f3_add(f3_scale(m->normal, c->normal_impulse),
                               f3_add(f3_scale(m->tangent[0], c->tangent_impulse[0]), f3_scale(m->tangent[1], c->tangent_impulse[1])));
            f3__apply(a, b, c->ra, c->rb, p);
        }
    }
}

/* use_bias 0 is the relax pass after the positions have moved: it takes the push-out velocity back out (pushing
   apart overlapping bodies must not leave them flying apart), but keeps bounces and the speculative limits */
static void solve_contacts(f3_world *w, int use_bias)
{
    for (int i = 0; i < w->manifolds.count; i++) {
        f3_manifold *m = &w->manifolds.items[i];
        f3_body *a = m->a, *b = m->b;
        if (m->rolling_resistance > 0.0f && m->rolling_radius > 0.0f) {
            /* an angular impulse against the relative spin, up to resistance * radius * contact force */
            f3_vec3 wr = f3_sub(b->angular_velocity, a->angular_velocity);
            float speed = f3_len(wr);
            if (speed > 1e-9f) {
                f3_vec3 dir = f3_scale(wr, 1.0f / speed);
                float k = f3_dot(dir, f3_m3_mul(&a->inv_inertia_world, dir)) + f3_dot(dir, f3_m3_mul(&b->inv_inertia_world, dir));
                if (k > 0.0f) {
                    float normal = 0.0f;
                    for (int p = 0; p < m->count; p++) normal += m->points[p].normal_impulse;
                    float limit = m->rolling_resistance * m->rolling_radius * normal;
                    f3_vec3 total = f3_madd(m->rolling_impulse, dir, -speed / k);
                    float l = f3_len(total);
                    if (l > limit) total = f3_scale(total, limit / l);
                    f3_vec3 delta = f3_sub(total, m->rolling_impulse);
                    m->rolling_impulse = total;
                    a->angular_velocity = f3_sub(a->angular_velocity, f3_m3_mul(&a->inv_inertia_world, delta));
                    b->angular_velocity = f3_add(b->angular_velocity, f3_m3_mul(&b->inv_inertia_world, delta));
                }
            }
        }
        for (int k = 0; k < m->count; k++) {
            f3_contact *c = &m->points[k];
            /* friction inside a circular cone */
            f3_vec3 dv = f3__relative_velocity(a, b, c->ra, c->rb);
            float j0 = c->tangent_impulse[0] - c->tangent_mass[0] * f3_dot(dv, m->tangent[0]);
            float j1 = c->tangent_impulse[1] - c->tangent_mass[1] * f3_dot(dv, m->tangent[1]);
            float limit = m->friction * c->normal_impulse, l2 = j0 * j0 + j1 * j1;
            if (l2 > limit * limit) {
                float s = l2 > 0.0f ? limit / sqrtf(l2) : 0.0f;
                j0 *= s;
                j1 *= s;
            }
            f3_vec3 p = f3_add(f3_scale(m->tangent[0], j0 - c->tangent_impulse[0]), f3_scale(m->tangent[1], j1 - c->tangent_impulse[1]));
            c->tangent_impulse[0] = j0;
            c->tangent_impulse[1] = j1;
            f3__apply(a, b, c->ra, c->rb, p);

            /* non-penetration */
            dv = f3__relative_velocity(a, b, c->ra, c->rb);
            float vn = f3_dot(dv, m->normal);
            float bias = use_bias || c->depth <= 0.0f ? c->bias : 0.0f;
            float target = c->restitution_bias > 0.0f ? f3_maxf(bias, c->restitution_bias) : bias;
            float jn = f3_maxf(c->normal_impulse - c->normal_mass * (vn - target), 0.0f);
            f3__apply(a, b, c->ra, c->rb, f3_scale(m->normal, jn - c->normal_impulse));
            c->normal_impulse = jn;
        }
    }
}

static void solve_joints(f3_world *w)
{
    for (int i = 0; i < w->joint_capacity; i++) {
        f3_joint *j = &w->joints[i];
        if (j->in_use && joint_awake(j)) f3__joint_solve(j, joint_a(w, j), j->b);
    }
}

static void solve_vehicles(f3_world *w, int use_bias)
{
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) f3__vehicle_solve(&w->vehicles[i], use_bias);
}

/* what the velocities left of the joints' errors is taken out of the positions */
static void correct_joints(f3_world *w)
{
    if (!w->joint_count) return;
    for (int it = 0; it < w->def.joint_iterations; it++)
        for (int i = 0; i < w->joint_capacity; i++) {
            f3_joint *j = &w->joints[i];
            if (j->in_use && joint_awake(j)) f3__joint_correct(j, joint_a(w, j), j->b);
        }
    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        if (b->in_use && b->type == F3_DYNAMIC && b->awake && b->joint_list >= 0) update_derived(b);
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the step                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

static void substep(f3_world *w, float h)
{
    const f3_world_def *d = &w->def;

    /* 1. forces */
    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != F3_DYNAMIC || !b->awake) continue;
        f3_vec3 acc = f3_madd(f3_scale(d->gravity, b->gravity_scale), b->force, b->inv_mass);
        b->linear_velocity = f3_madd(b->linear_velocity, acc, h);
        b->angular_velocity = f3_madd(b->angular_velocity, f3_m3_mul(&b->inv_inertia_world, b->torque), h);
        b->linear_velocity = f3_scale(b->linear_velocity, 1.0f / (1.0f + h * b->linear_damping));
        b->angular_velocity = f3_scale(b->angular_velocity, 1.0f / (1.0f + h * b->angular_damping));
        b->angular_velocity = lock_angular(b, b->angular_velocity); /* a value written straight into the field */
    }

    /* 2. pairs and contacts */
    find_pairs(w, h);
    f3_manifold_list swap = w->previous;
    w->previous = w->manifolds;
    w->manifolds = swap;
    w->manifolds.count = 0;
    build_hash(w);
    for (int i = 0; i < w->pair_count; i++) {
        f3_body *a = &w->bodies[w->pairs[i].a], *b = &w->bodies[w->pairs[i].b];
        int first = w->manifolds.count;
        float margin = d->contact_margin + a->speculative + b->speculative;
        f3__collide(a, b, margin, &w->manifolds, w->scratch, SCRATCH_TRIANGLES);
        for (int k = first; k < w->manifolds.count; k++) {
            f3_manifold *m = &w->manifolds.items[k];
            m->friction = sqrtf(f3_maxf(a->friction, 0.0f) * f3_maxf(b->friction, 0.0f));
            m->restitution = f3_maxf(a->restitution, b->restitution);
            f3_basis(m->normal, &m->tangent[0], &m->tangent[1]);
            /* rolling resistance needs something that rolls: the round shape's radius (a has the lower type) */
            m->rolling_resistance = f3_maxf(a->rolling_resistance, b->rolling_resistance);
            m->rolling_radius = a->shape.type <= F3_SHAPE_CAPSULE ? a->shape.radius : 0.0f;
            m->rolling_impulse = f3_v3_zero();
            const f3_manifold *old = find_previous(w, m);
            if (old) warm_start_from(m, old);
        }
    }

    /* the wheels look for the ground (a sleeping vehicle keeps what it stood on, for its island) */
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) f3__vehicle_sense(w, &w->vehicles[i]);

    /* 3. islands wake together */
    build_islands(w);
    wake_islands(w);

    /* 4. velocities: joints first, so the contacts have the last word against overlapping */
    prepare_contacts(w, h);
    for (int i = 0; i < w->joint_capacity; i++) {
        f3_joint *j = &w->joints[i];
        if (j->in_use && joint_awake(j)) f3__joint_prepare(j, joint_a(w, j), j->b, h);
    }
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) f3__vehicle_prepare(&w->vehicles[i], h, d);
    for (int it = 0; it < d->velocity_iterations; it++) {
        solve_joints(w);
        solve_vehicles(w, 1);
        solve_contacts(w, 1);
    }

    /* 5. positions */
    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        if (!b->in_use || b->type == F3_STATIC) continue;
        if (b->type == F3_DYNAMIC && !b->awake) continue;
        float v2 = f3_len2(b->linear_velocity), w2 = f3_len2(b->angular_velocity);
        if (v2 > MAX_LINEAR_SPEED * MAX_LINEAR_SPEED)
            b->linear_velocity = f3_scale(b->linear_velocity, MAX_LINEAR_SPEED / sqrtf(v2));
        if (w2 > MAX_ANGULAR_SPEED * MAX_ANGULAR_SPEED)
            b->angular_velocity = f3_scale(b->angular_velocity, MAX_ANGULAR_SPEED / sqrtf(w2));
        b->position = f3_madd(b->position, b->linear_velocity, h);
        b->orientation = f3_q_integrate(b->orientation, b->angular_velocity, h);
        update_derived(b);
    }
    correct_joints(w);

    /* 6. relax: velocities without the position correction */
    for (int it = 0; it < d->relax_iterations; it++) {
        solve_joints(w);
        solve_vehicles(w, 0);
        solve_contacts(w, 0);
    }
    for (int i = 0; i < w->joint_capacity; i++) {
        f3_joint *j = &w->joints[i];
        if (j->in_use && joint_awake(j)) f3__joint_finish(j);
    }
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) f3__vehicle_finish(&w->vehicles[i]);

    for (int i = 0; i < w->capacity; i++) {
        f3_body *b = &w->bodies[i];
        if (!b->in_use) continue;
        if (b->type == F3_DYNAMIC && b->awake) {
            int still = f3_len2(b->linear_velocity) < d->sleep_linear * d->sleep_linear &&
                        f3_len2(b->angular_velocity) < d->sleep_angular * d->sleep_angular;
            b->sleep_time = still ? b->sleep_time + h : 0.0f;
        }
    }

    /* 7. islands fall asleep together */
    sleep_islands(w);
    for (int i = 0; i < w->vehicle_capacity; i++) {
        f3_vehicle *v = &w->vehicles[i];
        if (!v->in_use || v->chassis->awake) continue;
        for (int k = 0; k < v->wheel_count; k++) v->wheels[k].spin = 0.0f;
    }
}

/* for f3_world_stats.step_ms only: timespec_get where there is C11 (or MSVC), the POSIX clock in C99, else clock() */
static double seconds_now(void)
{
#if defined(TIME_UTC) && (defined(_MSC_VER) || (defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L))
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#elif defined(CLOCK_MONOTONIC)
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#else
    return (double)clock() / (double)CLOCKS_PER_SEC;
#endif
}

void f3_world_step(f3_world *world, float dt)
{
    if (dt <= 0.0f) return;
    double begin = seconds_now();
    float h = dt / (float)world->def.substeps;
    for (int s = 0; s < world->def.substeps; s++) substep(world, h);
    for (int i = 0; i < world->capacity; i++) {
        f3_body *b = &world->bodies[i];
        b->force = b->torque = f3_v3_zero();
    }

    f3_world_stats *st = &world->stats;
    st->bodies = world->body_count;
    st->awake_bodies = 0;
    for (int i = 0; i < world->capacity; i++)
        if (world->bodies[i].in_use && world->bodies[i].type == F3_DYNAMIC && world->bodies[i].awake) st->awake_bodies++;
    st->joints = world->joint_count;
    st->vehicles = world->vehicle_count;
    st->pairs = world->pair_count;
    st->manifolds = world->manifolds.count;
    st->contacts = 0;
    for (int i = 0; i < world->manifolds.count; i++) st->contacts += world->manifolds.items[i].count;
    st->step_ms = (seconds_now() - begin) * 1000.0;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* ray casts                                                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

/* smallest t >= 0 with |o + d t - c| = r (o outside the sphere) */
static int ray_sphere(f3_vec3 o, f3_vec3 d, f3_vec3 c, float r, float *t)
{
    f3_vec3 m = f3_sub(o, c);
    float a = f3_dot(d, d), b = f3_dot(m, d), cc = f3_dot(m, m) - r * r;
    if (cc > 0.0f && b > 0.0f) return 0;
    float disc = b * b - a * cc;
    if (disc < 0.0f || a <= 0.0f) return 0;
    float s = (-b - sqrtf(disc)) / a;
    if (s < 0.0f) return 0; /* starts inside */
    *t = s;
    return 1;
}

int f3_body_raycast(const f3_body *body, f3_vec3 origin, f3_vec3 direction, float max_distance, f3_raycast_hit *hit)
{
    f3_vec3 o = f3_body_to_local(body, origin), d = f3_unrotate(body->orientation, direction);
    float t = FLT_MAX;
    f3_vec3 n = f3_v3(0.0f, 1.0f, 0.0f);
    int triangle = -1, found = 0;
    const f3_shape *s = &body->shape;
    switch (s->type) {
    case F3_SHAPE_SPHERE:
        if (ray_sphere(o, d, f3_v3_zero(), s->radius, &t)) { found = 1; n = f3_madd(o, d, t); }
        break;
    case F3_SHAPE_CAPSULE: {
        float hh = s->half_height, r = s->radius, tc;
        for (int k = 0; k < 2; k++) {
            f3_vec3 c = f3_v3(0.0f, k ? hh : -hh, 0.0f);
            if (ray_sphere(o, d, c, r, &tc) && tc < t) { t = tc; found = 1; n = f3_sub(f3_madd(o, d, tc), c); }
        }
        /* the side: an infinite cylinder around Y, cut to the core's length */
        float a = d.x * d.x + d.z * d.z, b = o.x * d.x + o.z * d.z, c = o.x * o.x + o.z * o.z - r * r;
        if (a > 1e-12f) {
            float disc = b * b - a * c;
            if (disc >= 0.0f) {
                tc = (-b - sqrtf(disc)) / a;
                float y = o.y + d.y * tc;
                if (tc >= 0.0f && tc < t && y >= -hh && y <= hh) {
                    t = tc;
                    found = 1;
                    n = f3_v3(o.x + d.x * tc, 0.0f, o.z + d.z * tc);
                }
            }
        }
        break;
    }
    case F3_SHAPE_BOX: {
        float t0 = 0.0f, t1 = FLT_MAX;
        int axis = -1;
        float sign = 1.0f;
        for (int k = 0; k < 3; k++) {
            float ok = f3_comp(o, k), dk = f3_comp(d, k), hk = f3_comp(s->half_extents, k);
            if (fabsf(dk) < 1e-12f) {
                if (ok < -hk || ok > hk) { t0 = 1.0f; t1 = 0.0f; break; }
                continue;
            }
            float n0 = (-hk - ok) / dk, f0 = (hk - ok) / dk, sg = -1.0f;
            if (n0 > f0) { float tmp = n0; n0 = f0; f0 = tmp; sg = 1.0f; }
            if (n0 > t0) { t0 = n0; axis = k; sign = sg; }
            if (f0 < t1) t1 = f0;
        }
        if (t0 <= t1 && axis >= 0) {
            t = t0;
            found = 1;
            n = f3_v3(axis == 0 ? sign : 0.0f, axis == 1 ? sign : 0.0f, axis == 2 ? sign : 0.0f);
        }
        break;
    }
    case F3_SHAPE_MESH:
        found = f3__mesh_raycast(s->mesh, o, d, max_distance, &t, &triangle, &n);
        break;
    }
    if (!found || t > max_distance) return 0;
    hit->body = (f3_body *)body;
    hit->distance = t;
    hit->point = f3_madd(origin, direction, t);
    hit->normal = f3_normalize(f3_rotate(body->orientation, n));
    hit->triangle = triangle;
    return 1;
}

int f3_world_raycast(f3_world *world, f3_vec3 origin, f3_vec3 direction, float max_distance, const f3_body *ignore,
                     f3_raycast_hit *hit)
{
    int found = 0;
    float best = max_distance;
    f3_vec3 inv = f3_v3(direction.x != 0.0f ? 1.0f / direction.x : 1e30f, direction.y != 0.0f ? 1.0f / direction.y : 1e30f,
                        direction.z != 0.0f ? 1.0f / direction.z : 1e30f);
    for (int i = 0; i < world->capacity; i++) {
        const f3_body *b = &world->bodies[i];
        if (!b->in_use || b == ignore) continue;
        /* bounds first */
        float t0 = 0.0f, t1 = best;
        int miss = 0;
        for (int k = 0; k < 3 && !miss; k++) {
            float ok = f3_comp(origin, k), ik = f3_comp(inv, k);
            float n = (f3_comp(b->aabb_min, k) - ok) * ik, f = (f3_comp(b->aabb_max, k) - ok) * ik;
            if (n > f) { float s = n; n = f; f = s; }
            if (n > t0) t0 = n;
            if (f < t1) t1 = f;
            miss = t0 > t1;
        }
        if (miss) continue;
        f3_raycast_hit h;
        if (f3_body_raycast(b, origin, direction, best, &h) && h.distance <= best) {
            best = h.distance;
            *hit = h;
            found = 1;
        }
    }
    return found;
}
