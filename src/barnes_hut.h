/* Derived from the supplied 2019 Galaxy Simulator. See README.md. */
#ifndef GALAXY_BARNES_HUT_H
#define GALAXY_BARNES_HUT_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

struct node_t {
    int particle, has_particle, has_children, depth;
    double min_x, max_x, min_y, max_y, total_mass, c_x, c_y;
    struct node_t *children;
};

void time_step(void);
void bounce(double *x, double *y, double *u, double *v);
void put_particle_in_tree(int particle, struct node_t *node);
void place_particle(int particle, struct node_t *node);
void set_node(struct node_t *node);
void free_node(struct node_t *node);
double calculate_mass(struct node_t *node);
double calculate_center_of_mass_x(struct node_t *node);
double calculate_center_of_mass_y(struct node_t *node);
void update_forces(void);
void update_forces_help(int particle, struct node_t *node);
void calculate_force(int particle, struct node_t *node, double r);

#endif
