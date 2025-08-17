#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_conformer_2.h>
#include <tuple>
#include <vector>
#include "include/custom_CDT.h"
#include "include/helper_functions.h"
#include <CGAL/draw_triangulation_2.h>
#include "include/steiner_algorithms.h"
#include <CGAL/Polygon_2.h>

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Triangulation_vertex_base_with_info_2<int, K> Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K> Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb> Tds;
typedef CGAL::Exact_predicates_tag Itag;
typedef Custom_Constrained_Delaunay_triangulation_2<K, Tds, Itag> CDT;  // CUSTOM CDT
typedef CDT::Point Point;
// typedef CDT::Face_handle Face_handle;
// typedef CDT::Vertex_handle Vertex_handle;


std::vector<Point> global_steiner_points; // DEFINE THE GLOBAL VARIABLE


// HELPER FUNCTIONS
// #############################################################################################################

Point calculate_circumcenter(const Point& p0, const Point& p1, const Point& p2) {
    K::FT dA = p0.x() * p0.x() + p0.y() * p0.y(); // DISTANCE FROM ORIGIN TO POINT FOR EACH POINT
    K::FT dB = p1.x() * p1.x() + p1.y() * p1.y();
    K::FT dC = p2.x() * p2.x() + p2.y() * p2.y();

    K::FT aux1 = (dA * (p2.y() - p1.y()) + dB * (p0.y() - p2.y()) + dC * (p1.y() - p0.y())); //CALCULATE THE AUXILIARIES (kathetos)
    K::FT aux2 = -(dA * (p2.x() - p1.x()) + dB * (p0.x() - p2.x()) + dC * (p1.x() - p0.x())); 
    K::FT div = (2 * (p0.x() * (p2.y() - p1.y()) + p1.x() * (p0.y() - p2.y()) + p2.x() * (p1.y() - p0.y()))); // DENOMINATOR CALCULATION

    if (div == 0) {
        throw std::runtime_error("Degenerate triangle with collinear points");
    }

    K::FT x = aux1 / div; // X-COORDINATE OF THE CIRCUMCENTER
    K::FT y = aux2 / div; // Y-COORDINATE OF THE CIRCUMCENTER
    return Point(x, y);
}

Point calculate_incenter(const Point& p0, const Point& p1, const Point& p2) {
    K::FT a2 = CGAL::squared_distance(p1, p2); // CALCULATE THE SQUARED DISTANCES
    K::FT b2 = CGAL::squared_distance(p0, p2);
    K::FT c2 = CGAL::squared_distance(p0, p1);

    // CONVERT THE SQUARED DISTANCES TO DOUBLE (FOR EXACT KERNEL) AND THEN SQUARE ROOT THEM
    double a = std::sqrt(CGAL::to_double(a2));
    double b = std::sqrt(CGAL::to_double(b2));
    double c = std::sqrt(CGAL::to_double(c2));

    //CONVERT COORDS AND CALCULATE THE INCENTER
    double x = (a * CGAL::to_double(p0.x()) + b * CGAL::to_double(p1.x()) + c * CGAL::to_double(p2.x())) / (a + b + c);
    double y = (a * CGAL::to_double(p0.y()) + b * CGAL::to_double(p1.y()) + c * CGAL::to_double(p2.y())) / (a + b + c);

    return Point(x, y);
}

Point calculate_orthocenter(const Point& p0, const Point& p1, const Point& p2) {
    K::FT x0 = p0.x(), y0 = p0.y(); // GET THE X AND Y COORDINATES OF THE POINTS
    K::FT x1 = p1.x(), y1 = p1.y();
    K::FT x2 = p2.x(), y2 = p2.y();

    K::FT d1 = x0 * (y1 - y2); // CALCULATE THE DETERMINANTS
    K::FT d2 = x1 * (y2 - y0); 
    K::FT d3 = x2 * (y0 - y1);
    K::FT d = 2 * (d1 + d2 + d3); // CALCULATE THE DENOMINATOR

    // if (d == 0) {
    //     throw std::runtime_error("Degenerate triangle with collinear points");
    // }

    K::FT x = ((x0 * x0 + y0 * y0) * (y1 - y2) + (x1 * x1 + y1 * y1) * (y2 - y0) + (x2 * x2 + y2 * y2) * (y0 - y1)) / d; // X-COORDINATE OF THE ORTHOCENTER
    K::FT y = ((x0 * x0 + y0 * y0) * (x2 - x1) + (x1 * x1 + y1 * y1) * (x0 - x2) + (x2 * x2 + y2 * y2) * (x1 - x0)) / d; // Y-COORDINATE OF THE ORTHOCENTER
    return Point(x, y);
}

// #############################################################################################################
// IMPLEMENTATIONS

std::tuple<int, int, CDT> steiner_median(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt; // COPY THE ORIGINAL CDT
    int obtuse_triangle_count = count_obtuse_triangles(cdt);// INITIALIZE COUNTERS
    int steiner_point_count = 0;

    // CALL THE FIND OBTUSE TRIANGLES FUNCTION TO GET THE INITIAL OBTUSE TRIANGLES
    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    // ITERATE OVER THE OBTUSE TRIANGLES
    for (auto face : obtuse_faces) {
        // GET THE VERTICES OF THE OBTUSE TRIANGLE
        Point p0 = face->vertex(0)->point();
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        // SAFE CHECK FOR CONSTRAINED EDGES, COMMENTED OUT FOR BETTER RESULTS
        // CDT::Edge edge1 = CDT::Edge(face, 0);
        // CDT::Edge edge2 = CDT::Edge(face, 1);
        // CDT::Edge edge3 = CDT::Edge(face, 2);
        // if (cdt.is_constrained(edge1) || cdt.is_constrained(edge2) || cdt.is_constrained(edge3)) {
        //     std::cout << "Skipping constrained face during Steiner point insertion." << std::endl;
        //     continue;
        // }

        // CALCULATE THE MEDIAN POINT OF THE TRIANGLE
        Point median((p0.x() + p1.x() + p2.x()) / 3, (p0.y() + p1.y() + p2.y()) / 3);

        // DEBUG
        //std::cout << "Inserting median point at: (" << median.x() << ", " << median.y() << ")" << std::endl;
        //std::cout << "Face vertices: (" << p0.x() << ", " << p0.y() << "), (" << p1.x() << ", " << p1.y() << "), (" << p2.x() << ", " << p2.y() << ")" << std::endl;

        // STORE THE CURRENT STATE OF THE TRIANGULATION
        CDT backup_cdt = cdt;

        // USE TRY-CATCH BLOCK TO HANDLE EXCEPTIONS AND REVERT THE CDT WHERE NEEDED
        try {
            if (!cdt.tds().is_valid()) { // CHECK IF THE TRIANGULATION IS VALID
                //std::cerr << "Triangulation is invalid before insertion." << std::endl;
                continue;
            }
            if (is_point_inside_boundary(Point_2(median.x(), median.y()), boundary_points)) {

                // INSERT THE POINT USING INSERT_NO_FLIP
                auto vh = cdt.insert_no_flip(median, face);
                if (vh == nullptr) {
                    //std::cerr << "Insertion failed, vertex handle is null." << std::endl;
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(median); // Add to global list
                //std::cout << "Steiner point count: " << steiner_point_count << std::endl;

                // CHECK TRIANGULATION VALIDITY AFTER INSERTION
                if (!cdt.tds().is_valid()) {
                    //std::cerr << "Triangulation became invalid after insertion." << std::endl;
                    cdt = backup_cdt; // REVERT TO THE BACKUP STATE
                    steiner_point_count--; // REVERT THE STEINER POINT COUNT
                    global_steiner_points.pop_back(); // Remove from global list if invalid
                    continue;
                }

                // CHECK IF THE NUMBER OF OBTUSE TRIANGLES HAS DECREASED (THE INSERTION HELPED DECREASE OBTUSE TRIANGLES)
                int new_obtuse_count = find_obtuse_triangles(cdt).size(); // GET THE NEW OBTUSE TRIANGLE COUNT AFTER INSERTION
                if (new_obtuse_count > obtuse_triangle_count) { // IF THE NEW COUNT IS HIGHER THAN THE INITIAL COUNT
                    //std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    //CGAL::draw(cdt);

                    cdt = backup_cdt; // REVERT TO THE BACKUP STATE
                    steiner_point_count--; // REVERT THE STEINER POINT COUNT
                    global_steiner_points.pop_back(); // Remove from global list if no improvement
                } else {
                    obtuse_triangle_count = new_obtuse_count; // UPDATE THE OBTUSE TRIANGLE COUNT, DONT REVERT
                }
            }

        } catch (const CGAL::Precondition_exception& e) { // HANDLE CGAL PRECONDITION EXCEPTIONS (ILLEGAL INSERTIONS MOSTLY)
            //std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            //std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        } catch (const std::exception& e) { // HANDLE OTHER EXCEPTIONS TO BE SURE
            //std::cerr << "Exception: " << e.what() << std::endl; // E.WHAT() RETURNS THE ERROR MESSAGE 
            cdt = backup_cdt;
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        }
    }

    //std::cout << "Final obtuse triangle count: " << obtuse_triangle_count << std::endl;
    //std::cout << "Final Steiner point count: " << steiner_point_count << std::endl;

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt); // RETURN THE FINAL COUNTS AND THE HOPEFULLY IMRPOVED CDT
}

std::tuple<int, int, CDT> steiner_angle_bisector(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt; 
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    // FIND INITIAL OBTUSE TRIANGLES
    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    // ITERATE OVER THE OBTUSE TRIANGLES
    for (auto face : obtuse_faces) {
        Point p0 = face->vertex(0)->point();
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        // CDT::Edge edge1 = CDT::Edge(face, 0);
        // CDT::Edge edge2 = CDT::Edge(face, 1);
        // CDT::Edge edge3 = CDT::Edge(face, 2);
        // if (cdt.is_constrained(edge1) || cdt.is_constrained(edge2) || cdt.is_constrained(edge3)) {
        //     std::cout << "Skipping constrained face during Steiner point insertion." << std::endl;
        //     continue;
        // }

        // GET THE ANGLE BISECTOR POINT OF THE TRIANGLE
        K::FT a2 = CGAL::squared_distance(p1, p2);
        K::FT b2 = CGAL::squared_distance(p0, p2);
        K::FT c2 = CGAL::squared_distance(p0, p1);

        K::FT x = (a2 * p0.x() + b2 * p1.x() + c2 * p2.x()) / (a2 + b2 + c2); // CALCULATE THE X AND Y COORDINATES
        K::FT y = (a2 * p0.y() + b2 * p1.y() + c2 * p2.y()) / (a2 + b2 + c2);
        Point angle_bisector_point(x, y); // CREATE THE POINT

        //std::cout << "Inserting angle bisector point at: (" << angle_bisector_point.x() << ", " << angle_bisector_point.y() << ")" << std::endl;
        //std::cout << "Face vertices: (" << p0.x() << ", " << p0.y() << "), (" << p1.x() << ", " << p1.y() << "), (" << p2.x() << ", " << p2.y() << ")" << std::endl;

        CDT backup_cdt = cdt;

        try {
            if (!cdt.tds().is_valid()) { // CHECK IF THE TRIANGULATION IS VALID
                //std::cerr << "Triangulation is invalid before insertion." << std::endl;
                continue;
            }

            if (is_point_inside_boundary(Point_2(angle_bisector_point.x(), angle_bisector_point.y()), boundary_points)) {
                auto vh = cdt.insert_no_flip(angle_bisector_point, face); // INSERT THE POINT USING INSERT_NO_FLIP
                if (vh == nullptr) {
                    //std::cerr << "Insertion failed, vertex handle is null." << std::endl;
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(angle_bisector_point); // Add to global list
                //std::cout << "Steiner point count: " << steiner_point_count << std::endl;

                if (!cdt.tds().is_valid()) { // CHECK TRIANGULATION VALIDITY AFTER INSERTION
                    //std::cerr << "Triangulation became invalid after insertion." << std::endl;
                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if invalid
                    continue;
                }

                int new_obtuse_count = find_obtuse_triangles(cdt).size(); // GET THE NEW OBTUSE TRIANGLE COUNT AFTER INSERTION
                if (new_obtuse_count > obtuse_triangle_count) { // IF THE NEW COUNT IS HIGHER THAN THE INITIAL COUNT
                    //std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    //CGAL::draw(cdt);

                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if no improvement
                } else {
                    obtuse_triangle_count = new_obtuse_count; 
                }
            }

        } catch (const CGAL::Precondition_exception& e) { // HANDLE CGAL PRECONDITION EXCEPTIONS (ILLEGAL INSERTIONS MOSTLY)
            // std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            // std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        } catch (const std::exception& e) { // HANDLE OTHER EXCEPTIONS TO BE SURE
            // std::cerr << "Exception: " << e.what() << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        }
    }

    // std::cout << "Final obtuse triangle count: " << obtuse_triangle_count << std::endl;
    // std::cout << "Final Steiner point count: " << steiner_point_count << std::endl;

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

std::tuple<int, int, CDT> steiner_union_center(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt; 
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    for (auto face : obtuse_faces) {
        Point p0 = face->vertex(0)->point();
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        // CDT::Edge edge1 = CDT::Edge(face, 0);
        // CDT::Edge edge2 = CDT::Edge(face, 1);
        // CDT::Edge edge3 = CDT::Edge(face, 2);
        // if (cdt.is_constrained(edge1) || cdt.is_constrained(edge2) || cdt.is_constrained(edge3)) {
        //     std::cout << "Skipping constrained face during Steiner point insertion." << std::endl;
        //     continue;
        // }

        // CALCULATE THE CENTROID, CIRCUMCENTER, INCENTER AND ORTHOCENTER OF THE TRIANGLE
        Point centroid((p0.x() + p1.x() + p2.x()) / 3, (p0.y() + p1.y() + p2.y()) / 3);
        Point circumcenter = calculate_circumcenter(p0, p1, p2);
        Point incenter = calculate_incenter(p0, p1, p2);
        Point orthocenter = calculate_orthocenter(p0, p1, p2);

        // CALCULATE THE UNION CENTER AS THE AVERAGE OF THE FOUR POINTS
        Point union_center(
            (centroid.x() + circumcenter.x() + incenter.x() + orthocenter.x()) / 4, // X
            (centroid.y() + circumcenter.y() + incenter.y() + orthocenter.y()) / 4 // Y
        );

        // std::cout << "Inserting union center point at: (" << union_center.x() << ", " << union_center.y() << ")" << std::endl;
        // std::cout << "Face vertices: (" << p0.x() << ", " << p0.y() << "), (" << p1.x() << ", " << p1.y() << "), (" << p2.x() << ", " << p2.y() << ")" << std::endl;

        CDT backup_cdt = cdt;

        try {
            if (!cdt.tds().is_valid()) { // CHECK IF THE TRIANGULATION IS VALID
                //std::cerr << "Triangulation is invalid before insertion." << std::endl;
                continue;
            }

            if (is_point_inside_boundary(Point_2(union_center.x(), union_center.y()), boundary_points)) {
                auto vh = cdt.insert_no_flip(union_center, face); // INSERT THE POINT USING INSERT_NO_FLIP
                if (vh == nullptr) {
                    //std::cerr << "Insertion failed, vertex handle is null." << std::endl;
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(union_center); // Add to global list
                //std::cout << "Steiner point count: " << steiner_point_count << std::endl;

                if (!cdt.tds().is_valid()) { // CHECK TRIANGULATION VALIDITY AFTER INSERTION
                    //std::cerr << "Triangulation became invalid after insertion." << std::endl;
                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if invalid
                    continue;
                }

                int new_obtuse_count = find_obtuse_triangles(cdt).size(); // GET THE NEW OBTUSE TRIANGLE COUNT AFTER INSERTION
                if (new_obtuse_count > obtuse_triangle_count) { // IF THE NEW COUNT IS HIGHER THAN THE INITIAL COUNT
                    //std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    //CGAL::draw(cdt);

                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if no improvement
                } else {
                    obtuse_triangle_count = new_obtuse_count; 
                }
            }

        } catch (const CGAL::Precondition_exception& e) { // HANDLE CGAL PRECONDITION EXCEPTIONS (ILLEGAL INSERTIONS MOSTLY)
            // std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            // std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        } catch (const std::exception& e) { // HANDLE OTHER EXCEPTIONS TO BE SURE
            // std::cerr << "Exception: " << e.what() << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        }
    }

    // std::cout << "Final obtuse triangle count: " << obtuse_triangle_count << std::endl;
    // std::cout << "Final Steiner point count: " << steiner_point_count << std::endl;

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

std::tuple<int, int, CDT> steiner_orthocenter(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt;
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    // Iterate over the obtuse faces
    for (auto face : obtuse_faces) {
        Point p0 = face->vertex(0)->point();
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        // CDT::Edge edge1 = CDT::Edge(face, 0);
        // CDT::Edge edge2 = CDT::Edge(face, 1);
        // CDT::Edge edge3 = CDT::Edge(face, 2);
        // if (cdt.is_constrained(edge1) || cdt.is_constrained(edge2) || cdt.is_constrained(edge3)) {
        //     std::cout << "Skipping constrained face during Steiner point insertion." << std::endl;
        //     continue;
        //}

        Point orthocenter = calculate_orthocenter(p0, p1, p2);

        // std::cout << "Inserting orthocenter point at: (" << orthocenter.x() << ", " << orthocenter.y() << ")" << std::endl;
        // std::cout << "Face vertices: (" << p0.x() << ", " << p0.y() << "), (" << p1.x() << ", " << p1.y() << "), (" << p2.x() << ", " << p2.y() << ")" << std::endl;

        CDT backup_cdt = cdt;

        try {
            if (!cdt.tds().is_valid()) {
                //std::cerr << "Triangulation is invalid before insertion." << std::endl;
                continue;
            }

            if (is_point_inside_boundary(Point_2(orthocenter.x(), orthocenter.y()), boundary_points)) {
                auto vh = cdt.insert_no_flip(orthocenter, face);
                if (vh == nullptr) {
                    //std::cerr << "Insertion failed, vertex handle is null." << std::endl;
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(orthocenter); // Add to global list
                //std::cout << "Steiner point count: " << steiner_point_count << std::endl;

                if (!cdt.tds().is_valid()) {
                    //std::cerr << "Triangulation became invalid after insertion." << std::endl;
                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if invalid
                    continue;
                }

                int new_obtuse_count = find_obtuse_triangles(cdt).size();
                if (new_obtuse_count > obtuse_triangle_count) {
                    //std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    //CGAL::draw(cdt);

                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if no improvement
                } else {
                    obtuse_triangle_count = new_obtuse_count; 
                }
            }

        } catch (const CGAL::Precondition_exception& e) {
            // std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            // std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        } catch (const std::exception& e) {
            // std::cerr << "Exception: " << e.what() << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        }
    }

    // std::cout << "Final obtuse triangle count: " << obtuse_triangle_count << std::endl;
    // std::cout << "Final Steiner point count: " << steiner_point_count << std::endl;

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

std::tuple<int, int, CDT> steiner_projection(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt;
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    for (auto face : obtuse_faces) {
        Point p0 = face->vertex(0)->point(); // GET THE POINTS OF THE TRIANGLE
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        Point obtuse_vertex, v1, v2;
        if (!is_non_obtuse(face, 0)) { // DETERMINE WHICH VERTEX IS THE OBTUSE VERTEX
            obtuse_vertex = p0;
            v1 = p1;
            v2 = p2;
        } else if (!is_non_obtuse(face, 1)) {
            obtuse_vertex = p1;
            v1 = p0;
            v2 = p2;
        } else {
            obtuse_vertex = p2;
            v1 = p0;
            v2 = p1;
        }

        K::FT dx = v2.x() - v1.x(); // CALCULATE THE DIFFERENCE IN X AND Y COORDINATES BETWEEN v1 AND v2
        K::FT dy = v2.y() - v1.y();
        K::FT t = ((obtuse_vertex.x() - v1.x()) * dx + (obtuse_vertex.y() - v1.y()) * dy) / (dx * dx + dy * dy); // CALCULATE THE PROJECTION PARAMETER

        //t = CGAL::max(K::FT(0), CGAL::min(K::FT(1), t)); // CLAMP, NOT OPTIMAL IN OUR CASE

        Point projection(v1.x() + t * dx, v1.y() + t * dy); // CALCULATE THE PROJECTION POINT

        CDT backup_cdt = cdt;

        try {
            if (!cdt.tds().is_valid()) {
                continue;
            }

            if (is_point_inside_boundary(Point_2(projection.x(), projection.y()), boundary_points)) {
                auto vh = cdt.insert_no_flip(projection, face);
                if (vh == nullptr) {
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(projection); // ADD TO GLOBAL LIST

                if (!cdt.tds().is_valid()) {
                    cdt = backup_cdt;
                    steiner_point_count--;
                    global_steiner_points.pop_back(); // REMOVE FROM GLOBAL LIST IF INVALID
                    continue;
                }

                int new_obtuse_count = count_obtuse_triangles(cdt);

                if (new_obtuse_count >= obtuse_triangle_count) {
                    //std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    cdt = backup_cdt;
                    steiner_point_count--;
                    global_steiner_points.pop_back(); // REMOVE FROM GLOBAL LIST IF NO IMPROVEMENT
                } else {
                    obtuse_triangle_count = new_obtuse_count;
                }
            }

        } catch (const CGAL::Precondition_exception& e) {
            //std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            //std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt;
            global_steiner_points.pop_back(); // REMOVE FROM GLOBAL LIST IF EXCEPTION OCCURS
        } catch (const std::exception& e) {
            //std::cerr << "Exception: " << e.what() << std::endl;
            cdt = backup_cdt;
            global_steiner_points.pop_back(); 
        }
    }

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

std::tuple<int, int, CDT> steiner_centroid(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt; 
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    for (auto face : obtuse_faces) {
        Point p0 = face->vertex(0)->point();
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        // CDT::Edge edge1 = CDT::Edge(face, 0);
        // CDT::Edge edge2 = CDT::Edge(face, 1);
        // CDT::Edge edge3 = CDT::Edge(face, 2);
        // if (cdt.is_constrained(edge1) || cdt.is_constrained(edge2) || cdt.is_constrained(edge3)) {
        //     std::cout << "Skipping constrained face during Steiner point insertion." << std::endl;
        //     continue;
        // }

        Point centroid((p0.x() + p1.x() + p2.x()) / 3, (p0.y() + p1.y() + p2.y()) / 3);

        // std::cout << "Inserting centroid point at: (" << centroid.x() << ", " << centroid.y() << ")" << std::endl;
        // std::cout << "Face vertices: (" << p0.x() << ", " << p0.y() << "), (" << p1.x() << ", " << p1.y() << "), (" << p2.x() << ", " << p2.y() << ")" << std::endl;

        CDT backup_cdt = cdt;

        try {
            if (!cdt.tds().is_valid()) {
               // std::cerr << "Triangulation is invalid before insertion." << std::endl;
                continue;
            }

            if (is_point_inside_boundary(Point_2(centroid.x(), centroid.y()), boundary_points)) {
                auto vh = cdt.insert_no_flip(centroid, face);
                if (vh == nullptr) {
                    // std::cerr << "Insertion failed, vertex handle is null." << std::endl;
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(centroid); // Add to global list
                // std::cout << "Steiner point count: " << steiner_point_count << std::endl;

                if (!cdt.tds().is_valid()) {
                    // std::cerr << "Triangulation became invalid after insertion." << std::endl;
                    cdt = backup_cdt; 
                    steiner_point_count--;
                    global_steiner_points.pop_back(); // Remove from global list if invalid
                    continue;
                }

                // CGAL::draw(cdt);

                int new_obtuse_count = find_obtuse_triangles(cdt).size();
                if (new_obtuse_count > obtuse_triangle_count) {
                    // std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    cdt = backup_cdt;
                    steiner_point_count--;
                    global_steiner_points.pop_back(); // Remove from global list if no improvement
                } else {
                    obtuse_triangle_count = new_obtuse_count; 
                }
            }

        } catch (const CGAL::Precondition_exception& e) {
            // std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            // std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        } catch (const std::exception& e) {
            // std::cerr << "Exception: " << e.what() << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        }
    }

    // std::cout << "Final obtuse triangle count: " << obtuse_triangle_count << std::endl;
    // std::cout << "Final Steiner point count: " << steiner_point_count << std::endl;

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

std::tuple<int, int, CDT> steiner_circumcenter(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt;
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    for (auto face : obtuse_faces) {
        Point p0 = face->vertex(0)->point();
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        // CDT::Edge edge1 = CDT::Edge(face, 0);
        // CDT::Edge edge2 = CDT::Edge(face, 1);
        // CDT::Edge edge3 = CDT::Edge(face, 2);
        // if (cdt.is_constrained(edge1) || cdt.is_constrained(edge2) || cdt.is_constrained(edge3)) {
        //     std::cout << "Skipping constrained face during Steiner point insertion." << std::endl;
        //     continue;
        // }

        Point circumcenter = calculate_circumcenter(p0, p1, p2);

        // std::cout << "Inserting circumcenter point at: (" << circumcenter.x() << ", " << circumcenter.y() << ")" << std::endl;
        // std::cout << "Face vertices: (" << p0.x() << ", " << p0.y() << "), (" << p1.x() << ", " << p1.y() << "), (" << p2.x() << ", " << p2.y() << ")" << std::endl;
        CDT backup_cdt = cdt;

        try {
            if (!cdt.tds().is_valid()) {
                //std::cerr << "Triangulation is invalid before insertion." << std::endl;
                continue;
            }

            if (is_point_inside_boundary(Point_2(circumcenter.x(), circumcenter.y()), boundary_points)) {
                // Insert the point using insert_no_flip
                auto vh = cdt.insert_no_flip(circumcenter, face);
                if (vh == nullptr) {
                    //std::cerr << "Insertion failed, vertex handle is null." << std::endl;
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(circumcenter); // Add to global list
                //std::cout << "Steiner point count: " << steiner_point_count << std::endl;

                if (!cdt.tds().is_valid()) {
                    //std::cerr << "Triangulation became invalid after insertion." << std::endl;
                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if invalid
                    continue;
                }

                int new_obtuse_count = find_obtuse_triangles(cdt).size();
                if (new_obtuse_count > obtuse_triangle_count) {
                    //std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    //CGAL::draw(cdt);

                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if no improvement
                } else {
                    obtuse_triangle_count = new_obtuse_count; 
                }
            }

        } catch (const CGAL::Precondition_exception& e) {
            // std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            // std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        } catch (const std::exception& e) {
            // std::cerr << "Exception: " << e.what() << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        }
    }

    // std::cout << "Final obtuse triangle count: " << obtuse_triangle_count << std::endl;
    // std::cout << "Final Steiner point count: " << steiner_point_count << std::endl;

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

std::tuple<int, int, CDT> steiner_incenter(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt; 
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    for (auto face : obtuse_faces) {
        Point p0 = face->vertex(0)->point();
        Point p1 = face->vertex(1)->point();
        Point p2 = face->vertex(2)->point();

        Point incenter = calculate_incenter(p0, p1, p2);

        // std::cout << "Inserting incenter point at: (" << incenter.x() << ", " << incenter.y() << ")" << std::endl;
        // std::cout << "Face vertices: (" << p0.x() << ", " << p0.y() << "), (" << p1.x() << ", " << p1.y() << "), (" << p2.x() << ", " << p2.y() << ")" << std::endl;

        CDT backup_cdt = cdt;

        try {
            if (!cdt.tds().is_valid()) {
                //std::cerr << "Triangulation is invalid before insertion." << std::endl;
                continue;
            }

            if (is_point_inside_boundary(Point_2(incenter.x(), incenter.y()), boundary_points)) {
                auto vh = cdt.insert_no_flip(incenter, face);
                if (vh == nullptr) {
                    //std::cerr << "Insertion failed, vertex handle is null." << std::endl;
                    continue;
                }
                steiner_point_count++;
                global_steiner_points.push_back(incenter); // Add to global list
                //std::cout << "Steiner point count: " << steiner_point_count << std::endl;

                if (!cdt.tds().is_valid()) {
                    //std::cerr << "Triangulation became invalid after insertion." << std::endl;
                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if invalid
                    continue;
                }

                int new_obtuse_count = find_obtuse_triangles(cdt).size();
                if (new_obtuse_count > obtuse_triangle_count) {
                    //std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                    //CGAL::draw(cdt);

                    cdt = backup_cdt; 
                    steiner_point_count--; 
                    global_steiner_points.pop_back(); // Remove from global list if no improvement
                } else {
                    obtuse_triangle_count = new_obtuse_count; // Update the obtuse triangle count
                }
            }

        } catch (const CGAL::Precondition_exception& e) {
            // std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
            // std::cerr << "Reverting to previous triangulation state." << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        } catch (const std::exception& e) {
            // std::cerr << "Exception: " << e.what() << std::endl;
            cdt = backup_cdt; 
            global_steiner_points.pop_back(); // Remove from global list if exception occurs
        }
    }

    // std::cout << "Final obtuse triangle count: " << obtuse_triangle_count << std::endl;
    // std::cout << "Final Steiner point count: " << steiner_point_count << std::endl;

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

std::tuple<int, int, CDT> steiner_polygon_center(const CDT& original_cdt, const std::vector<Point_2>& boundary_points) {
    CDT cdt = original_cdt;
    int obtuse_triangle_count = count_obtuse_triangles(cdt);
    int steiner_point_count = 0;

    std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

    for (auto face : obtuse_faces) { // ITERATE OVER THE OBTUSE TRIANGLES
        if (cdt.is_constrained(CDT::Edge(face, 0)) || cdt.is_constrained(CDT::Edge(face, 1)) || cdt.is_constrained(CDT::Edge(face, 2))) { // CHECK IF THE FACE IS CONSTRAINED (NECESSARY FOR THIS ALGORITHM)
            continue; // SKIP THE FACE IF CONSTRAINED
        }

        std::vector<Point> polygon; // CREATE A VECTOR TO STORE THE POINTS OF THE POLYGON
        polygon.push_back(face->vertex(0)->point()); // ADD THE VERTICES OF THE FACE TO THE POLYGON
        polygon.push_back(face->vertex(1)->point());
        polygon.push_back(face->vertex(2)->point());

        for (int i = 0; i < 3; ++i) { // ITERATE OVER THE NEIGHBORS OF THE FACE
            CDT::Face_handle neighbor = face->neighbor(i); // GET THE NEIGHBORS
            if (!cdt.is_constrained(CDT::Edge(neighbor, 0)) && !cdt.is_constrained(CDT::Edge(neighbor, 1)) && !cdt.is_constrained(CDT::Edge(neighbor, 2))) { // CHECK IF THE NEIGHBOR IS CONSTRAINED
                for (int j = 0; j < 3; ++j) { // ITERATE OVER THE VERTICES OF THE NEIGHBOR
                    if (!is_non_obtuse(neighbor, j)) { // CHECK IF THE VERTEX IS OBTUSE
                        polygon.push_back(neighbor->vertex((j + 1) % 3)->point()); // ADD THE VERTEX TO THE POLYGON
                        polygon.push_back(neighbor->vertex((j + 2) % 3)->point());
                    }
                }
            }
        }

        // REMOVE DUPLICATE POINTS FROM THE POLYGON BY:
        std::sort(polygon.begin(), polygon.end(), [](const Point& a, const Point& b) { // USE STD SORT TO SORT THE POINTS
            if (CGAL::to_double(a.x()) == CGAL::to_double(b.x())) { // IF THE X COORDINATES ARE EQUAL (SORT CRITERIA)
                return CGAL::to_double(a.y()) < CGAL::to_double(b.y()); // SORT BY Y COORDINATE
            }
            return CGAL::to_double(a.x()) < CGAL::to_double(b.x()); // ELSE SORT BY X COORDINATE
        });
        polygon.erase(std::unique(polygon.begin(), polygon.end()), polygon.end()); // REMOVE DUPLICATE POINTS WITH UNIQUE.

        // CONVEX CHECK FOR THE POLYGON
        bool is_convex = true; // FLAG
        int n = polygon.size(); // GET THE SIZE OF THE POLYGON (VERTICES)
        if (n >= 3) { // IF THE POLYGON HAS 3 OR MORE VERTICES (TRIANGLE>)
            bool is_positive = false;
            for (int i = 0; i < n; ++i) { // ITERATE OVER THE VERTICES
                auto dx1 = polygon[(i + 1) % n].x() - polygon[i].x(); // CALCULATE THE X DIFFERENCE (VERTX I AND THE NEXT [I+1])
                auto dy1 = polygon[(i + 1) % n].y() - polygon[i].y(); // CALCULATE THE Y DIFFERENCE
                auto dx2 = polygon[(i + 2) % n].x() - polygon[(i + 1) % n].x();  // CALCULATE THE X DIFFERENCE (VERTEX I+1 AND THE NEXT [I+2])
                auto dy2 = polygon[(i + 2) % n].y() - polygon[(i + 1) % n].y();
                auto cross_product = dx1 * dy2 - dy1 * dx2; // CALCULATE THE CROSS PRODUCT
                if (i == 0) { // FOR THE FIRST VERTEX
                    is_positive = cross_product > 0; // SET THE FLAG BASED ON THE CROSS PRODUCT (CLOCKWISE/COUNTERCLOCKWISE TURN )
                } else if ((cross_product > 0) != is_positive) { // IF THE CROSS PRODUCT CHANGES SIGN
                    is_convex = false; // THE POLYGON IS NOT CONVEX, AS THERE WAS A DIRECTION CHANGE
                    break; // BREAK OUT OF THE LOOP
                }
            }
        } else {
            is_convex = false; // IF THE POLYGON HAS LESS THAN 3 VERTICES, IT IS NOT CONVEX OBVIOUSLY
        }

        if (is_convex) {
            // CALCULATING THE CENTER OF THE POLYGON
            K::FT x_sum = 0;
            K::FT y_sum = 0;
            for (const auto& point : polygon) { // ITERATE OVER THE POINTS
                x_sum += point.x(); // SUM UP THE X COORDINATES
                y_sum += point.y(); // SUM UP THE Y COORDINATES
            }
            K::FT n_exact = K::FT(n); // CONVERT TO EXACT TYPE (KERNEL REQUIREMENT)
            Point center(x_sum / n_exact, y_sum / n_exact); // CALCULATE THE CENTER AS THE AVERAGE OF THE POINTS

            CDT backup_cdt = cdt;

            try {
                if (!cdt.tds().is_valid()) {
                    continue;
                }

                if (is_point_inside_boundary(Point_2(center.x(), center.y()), boundary_points)) {
                    auto vh = cdt.insert(center);
                    if (vh == nullptr) {
                        continue;
                    }
                    steiner_point_count++;
                    global_steiner_points.push_back(center); // Add to global list

                    if (!cdt.tds().is_valid()) {
                        cdt = backup_cdt;
                        steiner_point_count--;
                        global_steiner_points.pop_back(); // Remove from global list if invalid
                        continue;
                    }

                    int new_obtuse_count = count_obtuse_triangles(cdt);

                    if (new_obtuse_count >= obtuse_triangle_count) {
                        // std::cerr << "No improvement in obtuse triangle count. Reverting to previous state." << std::endl;
                        cdt = backup_cdt;
                        steiner_point_count--;
                        global_steiner_points.pop_back(); // Remove from global list if no improvement
                    } else {
                        obtuse_triangle_count = new_obtuse_count;
                    }
                }

            } catch (const CGAL::Precondition_exception& e) {
                // std::cerr << "CGAL Precondition Exception: " << e.what() << std::endl;
                // std::cerr << "Reverting to previous triangulation state." << std::endl;
                cdt = backup_cdt;
                global_steiner_points.pop_back(); // Remove from global list if exception occurs
            } catch (const std::exception& e) {
                // std::cerr << "Exception: " << e.what() << std::endl;
                cdt = backup_cdt;
                global_steiner_points.pop_back(); // Remove from global list if exception occurs
            }
        }
    }

    return std::make_tuple(obtuse_triangle_count, steiner_point_count, cdt);
}

void add_steiner_points(CDT& cdt, const std::vector<Point_2>& boundary_points) {
    // CLEAR THE GLOBAL STEINER POINTS LIST AND CALL EACH METHOD
    global_steiner_points.clear();
    auto [obtuse_median, s_points_median, cdt_median_result] = steiner_median(cdt, boundary_points);
    auto steiner_points_median = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_angle_bisector, s_points_angle_bisector, cdt_angle_bisector_result] = steiner_angle_bisector(cdt, boundary_points);
    auto steiner_points_angle_bisector = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_union_center, s_points_union_center, cdt_union_center_result] = steiner_union_center(cdt, boundary_points);
    auto steiner_points_union_center = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_orthocenter, s_points_orthocenter, cdt_orthocenter_result] = steiner_orthocenter(cdt, boundary_points);
    auto steiner_points_orthocenter = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_projection, s_points_projection, cdt_projection_result] = steiner_projection(cdt, boundary_points);
    auto steiner_points_projection = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_centroid, s_points_centroid, cdt_centroid_result] = steiner_centroid(cdt, boundary_points);
    auto steiner_points_centroid = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_circumcenter, s_points_circumcenter, cdt_circumcenter_result] = steiner_circumcenter(cdt, boundary_points);
    auto steiner_points_circumcenter = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_incenter, s_points_incenter, cdt_incenter_result] = steiner_incenter(cdt, boundary_points);
    auto steiner_points_incenter = global_steiner_points;

    global_steiner_points.clear();
    auto [obtuse_polygon_center, s_points_polygon_center, cdt_polygon_center_result] = steiner_polygon_center(cdt, boundary_points);
    auto steiner_points_polygon_center = global_steiner_points;

    // USE MIN TO FIND THE OPTIMAL METHOD (LEAST OBTUSE TRIANGLES)
    auto min_obtuse = std::min({
        std::make_tuple(obtuse_median, s_points_median, cdt_median_result, steiner_points_median, "median"),
        std::make_tuple(obtuse_angle_bisector, s_points_angle_bisector, cdt_angle_bisector_result, steiner_points_angle_bisector, "angle_bisector"),
        std::make_tuple(obtuse_union_center, s_points_union_center, cdt_union_center_result, steiner_points_union_center, "union_center"),
        std::make_tuple(obtuse_orthocenter, s_points_orthocenter, cdt_orthocenter_result, steiner_points_orthocenter, "orthocenter"),
        std::make_tuple(obtuse_projection, s_points_projection, cdt_projection_result, steiner_points_projection, "projection"),
        std::make_tuple(obtuse_centroid, s_points_centroid, cdt_centroid_result, steiner_points_centroid, "centroid"),
        std::make_tuple(obtuse_circumcenter, s_points_circumcenter, cdt_circumcenter_result, steiner_points_circumcenter, "circumcenter"),
        std::make_tuple(obtuse_incenter, s_points_incenter, cdt_incenter_result, steiner_points_incenter, "incenter"),
        std::make_tuple(obtuse_polygon_center, s_points_polygon_center, cdt_polygon_center_result, steiner_points_polygon_center, "polygon_center")
    }, [](const auto& a, const auto& b) {
        return std::get<0>(a) < std::get<0>(b); // COMPARE TUPLE0, WHICH IS THE OBTUSE TRIANGLE COUNT
    });

    // CHECK IF THE MINIMUM OBTUSE TRIANGLE COUNT IS THE SAME AS THE INITIAL COUNT
    if (std::get<0>(min_obtuse) >= count_obtuse_triangles(cdt)) { 
        std::cout << "No method was successful in reducing the number of obtuse triangles." << std::endl; // ALL METHODS UNSUCCESSFUL
    } else {
        std::cout << "Optimal method: " << std::get<4>(min_obtuse) << " with " << std::get<0>(min_obtuse) << " obtuse triangles." << std::endl; // PRINT THE OPTIMAL METHOD
    }
    // UPDATE THE CDT AND GLOBAL STEINER POINTS LIST WITH THE OPTIMAL METHOD
    cdt = std::get<2>(min_obtuse);
    global_steiner_points = std::get<3>(min_obtuse);

    
}