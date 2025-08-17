#ifndef MY_TRIANGULATION_OPERATIONS_H
#define MY_TRIANGULATION_OPERATIONS_H

#include <iostream>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include "custom_CDT.h"
#include "helper_functions.h"
#include <CGAL/Polygon_2.h>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Triangulation_vertex_base_with_info_2<int, K> Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K> Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb> Tds;
typedef CGAL::Exact_predicates_tag Itag;
typedef Custom_Constrained_Delaunay_triangulation_2<K, Tds, Itag> CDT;  // Custom CDT
typedef K::Point_2 Point_2;
typedef CGAL::Polygon_2<K> Polygon_2;
typedef CDT::Point Point;
typedef CDT::Vertex_handle Vertex_handle;


// CREATES A NON-OBTUSE TRIANGULATION
void create_non_obtuse_triangulation(
    const std::string& instance_uid, int num_points,
    const std::vector<int>& points_x, const std::vector<int>& points_y,
    const std::vector<int>& region_boundary,
    int num_constraints, const std::vector<std::vector<int>>& additional_constraints,
    const std::string& method, const boost::property_tree::ptree& parameters,
    const std::string& output_file, bool delaunay);

#endif
