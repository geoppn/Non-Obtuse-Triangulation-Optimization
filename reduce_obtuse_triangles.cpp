#include <iostream>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include "include/custom_CDT.h"
#include "include/helper_functions.h"
#include "include/steiner_algorithms.h"
#include "include/optimization_methods.h"
#include <CGAL/draw_triangulation_2.h>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <fstream>
#include <CGAL/Polygon_2.h>
#include <map>

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Polygon_2<K> Polygon_2;
typedef K::Point_2 Point_2;
typedef CDT::Point Point;
typedef CDT::Vertex_handle Vertex_handle;

// FUNCTION TO FLIP EDGES TO REDUCE OBTUSE TRIANGLES
void edge_flip_handler(CDT& cdt) {
    // COUNT INITIAL NUMBER OF OBTUSE TRIANGLES
    int obtuse_before = count_obtuse_triangles(cdt);
    //std::cout << "Number of obtuse triangles before edge flips: " << obtuse_before << std::endl;

    bool improved = true;
    while (improved) {
        improved = false;

        // ITERATE OVER ALL FINITE EDGES
        for (CDT::Finite_edges_iterator eit = cdt.finite_edges_begin(); eit != cdt.finite_edges_end(); ++eit) {
            CDT::Face_handle face1 = eit->first;
            int index1 = eit->second;

            // SKIP CONSTRAINED EDGES
            if (cdt.is_constrained(*eit)) {
                //std::cout << "Skipping constrained edge..." << std::endl;
                continue;
            }

            CDT::Face_handle face2 = face1->neighbor(index1);
            if (cdt.is_infinite(face1) || cdt.is_infinite(face2)) continue;

            // GET THE FOUR POINTS FORMING THE QUADRILATERAL
            auto v1 = face1->vertex(cdt.ccw(index1));
            auto v2 = face1->vertex(cdt.cw(index1));
            auto v3 = face1->vertex(index1);
            auto v4 = face2->vertex(cdt.ccw(cdt.mirror_index(face1, index1)));

            // CHECK IF THE FOUR POINTS FORM A CONVEX QUADRILATERAL
            if (!is_convex_quad(v1, v2, v3, v4)) {
                //std::cout << "Skipping this edge to avoid non-convex quadrilateral." << std::endl;
                continue;
            }

            // CHECK IF THE TRIANGLES ARE OBTUSE
            bool face1_obtuse = !is_non_obtuse(face1, index1);
            bool face2_obtuse = !is_non_obtuse(face2, cdt.mirror_index(face1, index1));

            if (!face1_obtuse && !face2_obtuse) {
                continue;  // BOTH TRIANGLES ARE ALREADY NON-OBTUSE
            }

            try {
                cdt.flip(face1, index1);  // TRY FLIPPING THE EDGE

                // CHECK IF THE FLIP IMPROVED THE SITUATION
                bool face1_after_flip = is_non_obtuse(face1, index1);
                bool face2_after_flip = is_non_obtuse(face2, cdt.mirror_index(face1, index1));

                if (face1_after_flip && face2_after_flip) {
                    //std::cout << "Edge flip improved the triangulation." << std::endl;
                    improved = true;
                } else {
                    cdt.flip(face1, index1);  // UNDO THE FLIP IF IT DIDN'T HELP
                    //std::cout << "Edge flip reverted." << std::endl;
                }
            } catch (const std::exception& e) {
                //std::cout << "Unexpected error during edge flip: " << e.what() << std::endl;
                cdt.flip(face1, index1);  // UNDO THE FLIP IF SOMETHING WENT WRONG
            }
        }
    }

    // COUNT FINAL NUMBER OF OBTUSE TRIANGLES
    //int obtuse_after = count_obtuse_triangles(cdt);
    //std::cout << "Number of obtuse triangles after edge flips: " << obtuse_after << std::endl;
}

// HELPER FUNCTION TO FORMAT NUMBERS WITHOUT EXPONENTIAL NOTATION
std::string format_number(double value, int precision = 2) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(precision) << value;
    return oss.str();
}

// OUTPUT JSON GENERATION FUNCTION
boost::property_tree::ptree generate_json_output(const std::string& instance_uid, const std::vector<Point>& steiner_points, const CDT& cdt, int obtuse_count, const std::string& method, const boost::property_tree::ptree& parameters) {
    boost::property_tree::ptree output;
    output.put("content_type", "CG_SHOP_2025_Solution");
    output.put("instance_uid", instance_uid);
    output.put("obtuse_count", obtuse_count); // ERG2 V
    output.put("method", method);
    
    // CREATE A NEW PTREE FOR FORMATTED PARAMETERS
    boost::property_tree::ptree formatted_parameters;
    
    // ITERATE THROUGH THE EXISTING PARAMETERS AND FORMAT THEM
    for (const auto& param : parameters) {
        std::string key = param.first;
        std::string value_str = param.second.get_value<std::string>();
        
        // CONVERT STRING TO DOUBLE
        double value = std::stod(value_str);
        
        // FORMAT THE NUMBER WITHOUT EXPONENTIAL NOTATION
        std::string formatted_value = format_number(value, 2); // 2 DECIMAL PLACES
        
        // INSERT INTO FORMATTED_PARAMETERS AS A STRING
        formatted_parameters.put(key, formatted_value);
    }
    
    // ADD THE FORMATTED PARAMETERS TO THE OUTPUT
    output.add_child("parameters", formatted_parameters);

    // SERIALIZE STEINER POINTS WITH FORMATTED COORDINATES
    boost::property_tree::ptree steiner_points_x, steiner_points_y;
    for (const auto& point : steiner_points) {
        boost::property_tree::ptree x_node, y_node;
        x_node.put("", format_number(CGAL::to_double(point.x()), 2)); // ADD THE X COORDINATE TO THE JSON
        y_node.put("", format_number(CGAL::to_double(point.y()), 2)); // ADD THE Y COORDINATE TO THE JSON
        steiner_points_x.push_back(std::make_pair("", x_node));
        steiner_points_y.push_back(std::make_pair("", y_node));
    }
    output.add_child("steiner_points_x", steiner_points_x); // ADD THE STEINER POINTS TO THE JSON
    output.add_child("steiner_points_y", steiner_points_y);

    // SERIALIZE EDGES
    boost::property_tree::ptree edges; // TREE TO STORE THE EDGES
    std::map<Vertex_handle, int> vertex_index_map;  // C++ MAP TO STORE THE INDEX OF EACH VERTEX
    int index = 0; // INDEX COUNTER
    for (auto vit = cdt.finite_vertices_begin(); vit != cdt.finite_vertices_end(); ++vit) { // ITERATE OVER ALL VERTICES
        vertex_index_map[vit] = index++; // ADD THE VERTEX TO THE MAP WITH AN INCREMENTAL INDEX
    }
    for (auto eit = cdt.finite_edges_begin(); eit != cdt.finite_edges_end(); ++eit) { // ITERATE OVER ALL EDGES
        auto v1 = eit->first->vertex((eit->second + 1) % 3); // GET THE FIRST VERTEX
        auto v2 = eit->first->vertex((eit->second + 2) % 3); // GET THE SECOND VERTEX
        
        // CREATE PROPERTY TREE FOR THE 2 VERTICES OF THE EDGE
        boost::property_tree::ptree edge;
        boost::property_tree::ptree v1_node;
        boost::property_tree::ptree v2_node;
        v1_node.put("", vertex_index_map[v1]); 
        v2_node.put("", vertex_index_map[v2]);
        edge.push_back(std::make_pair("", v1_node)); // ADD THE FIRST VERTEX TO THE EDGE
        edge.push_back(std::make_pair("", v2_node)); // ADD THE SECOND VERTEX TO THE EDGE
        edges.push_back(std::make_pair("", edge)); // ADD THE EDGE TO THE EDGES TREE
    }
    output.add_child("edges", edges); // ADD THE EDGES TO THE JSON
    // ADD RANDOMIZATION FLAG
    output.put("randomization", randomization_occurred ? "true" : "false");

    return output;
}

// MAIN FUNCTION TO CREATE NON-OBTUSE TRIANGULATION
void create_non_obtuse_triangulation(
    const std::string& instance_uid, int num_points,
    const std::vector<int>& points_x, const std::vector<int>& points_y,
    const std::vector<int>& region_boundary,
    int num_constraints, const std::vector<std::vector<int>>& additional_constraints,
    const std::string& method, const boost::property_tree::ptree& parameters,
    const std::string& output_file,  bool delaunay) {
    
    CDT cdt;    // CDT OBJECT TO HOLD TRIANGULATION

    // INSERT ALL POINTS INTO THE CDT
    std::vector<Vertex_handle> vertex_handles(num_points);
    for (int i = 0; i < num_points; ++i) {
        Point_2 p(points_x[i], points_y[i]);
        vertex_handles[i] = cdt.insert(p);
    }

    // INSERT CONSTRAINTS FOR THE REGION BOUNDARY
    std::vector<Vertex_handle> boundary_vertex_handles;
    for (int idx : region_boundary) {
        boundary_vertex_handles.push_back(vertex_handles[idx]);
    }
    for (size_t i = 0; i < boundary_vertex_handles.size(); ++i) {
        cdt.insert_constraint(boundary_vertex_handles[i], boundary_vertex_handles[(i + 1) % boundary_vertex_handles.size()]);
    }

    // INSERT THE ADDITIONAL USER CONSTRAINTS INTO THE CDT
    std::vector<std::pair<int, int>> constraint_pairs; 
    
    for (const auto& constraint : additional_constraints) {
        int start_idx = constraint[0]; // CONSTRAINT STRUCTURE [0] - [1]
        int end_idx = constraint[1];
        if (start_idx >= vertex_handles.size() || end_idx >= vertex_handles.size()) {
            std::cerr << "Invalid constraint indices: " << start_idx << ", " << end_idx << std::endl;
            continue;
        }
        cdt.insert_constraint(vertex_handles[start_idx], vertex_handles[end_idx]);

        constraint_pairs.emplace_back(std::make_pair(start_idx, end_idx)); // FOR CATEGORY DETERMINATION
    }

    // LOAD BOUNDARY POINTS BASED ONLY ON REGION BOUNDARY
    std::vector<Point_2> boundary_points;
    for(int idx : region_boundary){
        // VALIDATE INDEX
        if(idx < 0 || idx >= num_points){
            std::cerr << "Invalid region_boundary index: " << idx << std::endl;
            continue;
        }
        boundary_points.emplace_back(points_x[idx], points_y[idx]);
    }

    // DETERMINE THE CATEGORY OF THE PSLG
    PSLGCategory category = determine_category(boundary_points, constraint_pairs);
    
    // NUMBER OF OBTUSE TRIANGLES & CDT VISUALIZATION BEFORE
    std::cout << "Starting number of obtuse triangles: " << count_obtuse_triangles(cdt) << std::endl;
    //CGAL::draw(cdt); 

    if (delaunay) {
        edge_flip_handler(cdt); // CALL THE EDGE FLIP HANDLER FUNCTION
        add_steiner_points(cdt, boundary_points); // CALL THE ADD STEINER POINTS FUNCTION
        // NUMBER OF OBTUSE TRIANGLES & CDT VISUALIZATION AFTER
        std::cout << "Number of obtuse triangles after assignment 1 algorithms: " << count_obtuse_triangles(cdt) << std::endl;
        //CGAL::draw(cdt); // DRAW THE CDT [DISPLAY INTERMEDIATE RESULT]
    }

    // EXTRACT PARAMETERS FOR THE OPTIMIZATION METHOD
    int L = parameters.get<int>("L", 1000); // DEFAULT VALUES NEEDED, 1000

    // CALL THE APPROPRIATE OPTIMIZATION FUNCTION BASED ON THE METHOD AND ITS ACCORDING ARGS
    if (method == "local") {
        local_search_optimization(cdt, L, boundary_points);
    } else if (method == "sa") {
        double alpha = parameters.get<double>("alpha", 1.0);
        double beta = parameters.get<double>("beta", 1.0);
        simulated_annealing_optimization(cdt, L, alpha, beta, boundary_points);
    } else if (method == "ant") {
        int kappa = parameters.get<int>("kappa", 10);
        double alpha = parameters.get<double>("alpha", 1.0);
        double beta = parameters.get<double>("beta", 1.0);
        double xi = parameters.get<double>("xi", 1.0);
        double psi = parameters.get<double>("psi", 1.0);
        double lambda = parameters.get<double>("lambda", 0.5);
        ant_colony_optimization(cdt, L, kappa, alpha, beta, xi, psi, lambda, boundary_points);
    } else if (method == "auto"){
        int kappa = parameters.get<int>("kappa", 10);
        double alpha = parameters.get<double>("alpha", 1.0);
        double beta = parameters.get<double>("beta", 1.0);
        double xi = parameters.get<double>("xi", 1.0);
        double psi = parameters.get<double>("psi", 1.0);
        double lambda = parameters.get<double>("lambda", 0.5);
        if (category == PSLGCategory::Convex_NoConstraints){ // A
            simulated_annealing_optimization(cdt, L, alpha, beta, boundary_points);
        }else if (category == PSLGCategory::Convex_OpenConstraints){ // B
            local_search_optimization(cdt, L, boundary_points);
        }else if (category == PSLGCategory::Convex_ClosedConstraints){ // Γ
            local_search_optimization(cdt, L, boundary_points);
        }else if (category == PSLGCategory::NonConvex_AxisAligned){ // Δ
            simulated_annealing_optimization(cdt, L, alpha, beta, boundary_points);
        }else if (category == PSLGCategory::NonConvex_Irregular){ // Ε
            ant_colony_optimization(cdt, L, kappa, alpha, beta, xi, psi, lambda, boundary_points);
        }
    } else {
        std::cerr << "Unknown optimization method: " << method << std::endl;
        return;
    }

    // NUMBER OF OBTUSE TRIANGLES & CDT VISUALIZATION AFTER OPTIMIZATION
    int obtuse_count = count_obtuse_triangles(cdt);
    std::cout << "Final number of obtuse triangles: " << obtuse_count << std::endl;
    //std::cout << "Number of Steiner points added: " << global_steiner_points.size() << std::endl; // TEMP
    //CGAL::draw(cdt); // DRAW THE CDT [DISPLAY FINAL RESULT]

    boost::property_tree::ptree json_output = generate_json_output(instance_uid, global_steiner_points, cdt, obtuse_count, method, parameters); // GENERATE JSON OUTPUT
    
    // WRITE JSON TO OUTPUT FILE
    std::ofstream file(output_file);
    if (file.is_open()) {
        boost::property_tree::write_json(file, json_output);
        file.close();
    } else {
        std::cerr << "Unable to open file: " << output_file << std::endl;
    }
}