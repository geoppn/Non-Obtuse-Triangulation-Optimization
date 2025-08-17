#ifndef STEINER_POINT_INSERTION_H
#define STEINER_POINT_INSERTION_H

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <tuple>
#include "custom_CDT.h"
#include <vector>
#include <CGAL/Polygon_2.h>

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Triangulation_vertex_base_with_info_2<int, K> Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K> Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb> Tds;
typedef CGAL::Exact_predicates_tag Itag;
typedef Custom_Constrained_Delaunay_triangulation_2<K, Tds, Itag> CDT;  // Use the custom CDT
typedef CDT::Point Point;
typedef CDT::Vertex_handle Vertex_handle;
typedef CGAL::Polygon_2<K> Polygon_2;
typedef K::Point_2 Point_2;

extern std::vector<Point> global_steiner_points; // GLOBAL LIST FOR JSON OUTPUT

Point calculate_circumcenter(const Point& p0, const Point& p1, const Point& p2);

// ADDS STEINER POINTS USING THE MEDIAN METHOD 
std::tuple<int, int, CDT> steiner_median(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// ADDS STEINER POINTS USING THE ANGLE BISECTOR METHOD
std::tuple<int, int, CDT> steiner_angle_bisector(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// ADDS STEINER POINTS USING THE UNION CENTER METHOD
std::tuple<int, int, CDT> steiner_union_center(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// ADDS STEINER POINTS USING THE ORTHOCENTER METHOD
std::tuple<int, int, CDT> steiner_orthocenter(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// ADDS STEINER POINTS USING THE PROJECTION METHOD
std::tuple<int, int, CDT> steiner_projection(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// ADDS STEINER POINTS USING THE CENTROID METHOD
std::tuple<int, int, CDT> steiner_centroid(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// ADDS STEINER POINTS USING THE CIRCUMCENTER METHOD
std::tuple<int, int, CDT> steiner_circumcenter(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// ADDS STEINER POINTS USING THE INCENTER METHOD
std::tuple<int, int, CDT> steiner_incenter(const CDT& original_cdt, const std::vector<Point_2>& boundary_points);

// COMPARES ALL STEINER POINT INSERTION METHODS AND RETURNS THE BEST ONE
void add_steiner_points(CDT& cdt, const std::vector<Point_2>& boundary_points);


#endif