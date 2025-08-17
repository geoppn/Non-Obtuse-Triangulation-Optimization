#ifndef MY_TRIANGULATION_UTILS_H
#define MY_TRIANGULATION_UTILS_H

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/Constrained_triangulation_face_base_2.h>
#include <CGAL/Triangulation_data_structure_2.h>
#include <CGAL/Polygon_2.h>
#include "custom_CDT.h"

enum class PSLGCategory {
    Convex_NoConstraints,         // Α
    Convex_OpenConstraints,       // Β
    Convex_ClosedConstraints,     // Γ
    NonConvex_AxisAligned,        // Δ
    NonConvex_Irregular            // Ε
};

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Triangulation_vertex_base_with_info_2<int, K> Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K> Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb> Tds;
typedef CGAL::Exact_predicates_tag Itag;
typedef Custom_Constrained_Delaunay_triangulation_2<K, Tds, Itag> CDT;  // Custom CDT
typedef K::Point_2 Point_2;
typedef CGAL::Polygon_2<K> Polygon_2;
typedef CGAL::Simple_cartesian<double> Sc;

CDT::Face_handle select_most_obtuse_triangle(const std::vector<CDT::Face_handle>& obtuse_faces);

double calculate_angle(const CDT::Face_handle& face, int vertex_index);

struct pair_hash {
    std::size_t operator()(const std::pair<int, int>& p) const;
};

bool is_boundary_convex(const std::vector<Point_2>& boundary_points); 

bool are_boundary_edges_axis_aligned(const std::vector<Point_2>& boundary_points);

bool are_constraints_closed(const std::vector<std::pair<int, int>>& constraints, int num_points);

bool is_axis_aligned(const std::pair<int, int>& constraint, const std::vector<Point_2>& points);

// DETERMINE THE CATEGORY OF THE PSLG
PSLGCategory determine_category(const std::vector<Point_2>& boundary_points, const std::vector<std::pair<int, int>>& additional_constraints);

// CHECKS IF A POINT IS WITHIN THE REGION BOUNDARY
bool is_point_inside_boundary(const Point_2& point, const std::vector<Point_2>& boundary_points);

// CHECKS IF A TRIANGLE IS NON-OBTUSE
bool is_non_obtuse(const CDT::Face_handle& face, int index);

// COUNTS THE NUMBER OF OBTUSE TRIANGLES IN THE CDT
int count_obtuse_triangles(CDT& cdt);

// FINDS AND RETURNS ALL OBTUSE TRIANGLES IN THE CDT
std::vector<CDT::Face_handle> find_obtuse_triangles(const CDT& cdt);

// CHECKS IF FOUR VERTICES FORM A CONVEX QUADRILATERAL
bool is_convex_quad(CDT::Vertex_handle v1, CDT::Vertex_handle v2, CDT::Vertex_handle v3, CDT::Vertex_handle v4);

#endif
