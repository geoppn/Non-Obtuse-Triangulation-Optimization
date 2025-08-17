#ifndef OPTIMIZATION_METHODS_H
#define OPTIMIZATION_METHODS_H

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/Triangulation_face_base_with_info_2.h>
#include <CGAL/Triangulation_data_structure_2.h>
#include "include/custom_CDT.h"
#include "include/helper_functions.h"
#include <CGAL/Polygon_2.h>


extern bool randomization_occurred; // EXTERNAL FLAG FOR RANDOMIZATION


typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Triangulation_vertex_base_with_info_2<int, K> Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K> Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb> Tds;
typedef Custom_Constrained_Delaunay_triangulation_2<K, Tds, Itag> CDT; 
typedef CGAL::Polygon_2<K> Polygon_2;
typedef K::Point_2 Point_2;


void local_search_optimization(CDT& cdt, int L, const std::vector<Point_2>& boundary_points);
void simulated_annealing_optimization(CDT& cdt, int L, double alpha, double beta, const std::vector<Point_2>& boundary_points);
void ant_colony_optimization(CDT& cdt, int L, int kappa, double alpha, double beta, double xi, double psi, double lambda, const std::vector<Point_2>& boundary_points);

#endif