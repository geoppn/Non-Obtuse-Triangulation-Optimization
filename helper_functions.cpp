#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/Constrained_triangulation_face_base_2.h>
#include <CGAL/Triangulation_data_structure_2.h>
#include "include/custom_CDT.h"
#include "include/helper_functions.h"
#include <CGAL/Kernel/global_functions.h>
#include <CGAL/Polygon_2.h>
#include <queue>
#include <CGAL/convex_hull_2.h>
#include <CGAL/number_utils.h>


typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Triangulation_vertex_base_with_info_2<int, K> Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K> Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb> Tds;
typedef CGAL::Exact_predicates_tag Itag;
typedef Custom_Constrained_Delaunay_triangulation_2<K, Tds, Itag> CDT;  // Custom CDT
typedef CDT::Point Point;
typedef CGAL::Polygon_2<K> Polygon_2;
typedef K::Point_2 Point_2;
typedef CGAL::Simple_cartesian<double> Sc;

// STRATEGIC GAUSSEAN INSERTION HELP FUNCS

// FUNCTION TO SELECT THE MOST OBTUSE TRIANGLE
CDT::Face_handle select_most_obtuse_triangle(const std::vector<CDT::Face_handle>& obtuse_faces) {
    double max_obtuse_angle = 0.0;
    CDT::Face_handle most_obtuse_face = nullptr;

    for (const auto& face : obtuse_faces) {
        // Calculate the maximum angle in the triangle
        double angle_a = calculate_angle(face, 0);
        double angle_b = calculate_angle(face, 1);
        double angle_c = calculate_angle(face, 2);
        double max_angle = std::max({ angle_a, angle_b, angle_c });

        if (max_angle > max_obtuse_angle) {
            max_obtuse_angle = max_angle;
            most_obtuse_face = face;
        }
    }

    return most_obtuse_face;
}

// FUNCTION TO CALCULATE THE ANGLE AT A GIVEN VERTEX
double calculate_angle(const CDT::Face_handle& face, int vertex_index) {
    // Extract points
    Point_2 a = face->vertex(vertex_index)->point();
    Point_2 b = face->vertex((vertex_index + 1) % 3)->point();
    Point_2 c = face->vertex((vertex_index + 2) % 3)->point();

    // Convert to vectors
    double ab_x = CGAL::to_double(b.x()) - CGAL::to_double(a.x());
    double ab_y = CGAL::to_double(b.y()) - CGAL::to_double(a.y());
    double cb_x = CGAL::to_double(b.x()) - CGAL::to_double(c.x());
    double cb_y = CGAL::to_double(b.y()) - CGAL::to_double(c.y());

    // Calculate dot product and magnitudes
    double dot = ab_x * cb_x + ab_y * cb_y;
    double mag_ab = std::sqrt(ab_x * ab_x + ab_y * ab_y);
    double mag_cb = std::sqrt(cb_x * cb_x + cb_y * cb_y);

    // Calculate angle in degrees
    double angle_rad = std::acos(dot / (mag_ab * mag_cb));
    double angle_deg = angle_rad * (180.0 / M_PI);

    return angle_deg;
}

// ERG3, CATEGORY ANALYZER HELPERS AND MAIN FUNC.
// FULL HASH FUNCTION FOR PAIRS
std::size_t pair_hash::operator()(const std::pair<int, int>& p) const {
    return std::hash<int>()(p.first) ^ (std::hash<int>()(p.second) << 1);
}

// FUNCTION TO CHECK IF BOUNDARY IS CONVEX
bool is_boundary_convex(const std::vector<Point_2>& boundary_points) {
    // CALCULATE THE CONVEX HULL OF THE BOUNDARY POINTS
    std::vector<Point_2> convex_hull;
    CGAL::convex_hull_2(boundary_points.begin(), boundary_points.end(), std::back_inserter(convex_hull));

    // DEBUG PRINT: SIZE COMPARISON
    //std::cout << "CONVEX HULL SIZE: " << convex_hull.size() << " | BOUNDARY POINTS SIZE: " << boundary_points.size() << std::endl;

    // CHECK IF CONVEX HULL SIZE EQUALS BOUNDARY POINTS SIZE
    if (convex_hull.size() != boundary_points.size()) {
        //std::cout << "BOUNDARY IS NOT CONVEX BASED ON SIZE DIFFERENCE." << std::endl;
        return false;
    }

    // VERIFY THAT ALL BOUNDARY POINTS ARE IN THE CONVEX HULL
    std::unordered_set<std::pair<int, int>, pair_hash> hull_set;
    for (const auto& point : convex_hull) {
        hull_set.emplace(static_cast<int>(CGAL::to_double(point.x())), static_cast<int>(CGAL::to_double(point.y())));
    }

    bool all_points_in_hull = true;
    for (const auto& point : boundary_points) {
        std::pair<int, int> p(static_cast<int>(CGAL::to_double(point.x())), static_cast<int>(CGAL::to_double(point.y())));
        if (hull_set.find(p) == hull_set.end()) {
            all_points_in_hull = false;
            //std::cout << "POINT (" << p.first << ", " << p.second << ") NOT IN CONVEX HULL." << std::endl;
            break;
        }
    }

    // if (all_points_in_hull) {
    //     std::cout << "BOUNDARY IS CONVEX." << std::endl;
    // } else {
    //     std::cout << "BOUNDARY IS NOT CONVEX." << std::endl;
    // }

    return all_points_in_hull;
}

// FUNCTION TO CHECK IF ALL BOUNDARY EDGES ARE AXIS-ALIGNED
bool are_boundary_edges_axis_aligned(const std::vector<Point_2>& boundary_points) {
    const double EPSILON = 1e-9;

    // DEBUG PRINT: CHECKING BOUNDARY EDGES
    //std::cout << "CHECKING IF ALL BOUNDARY EDGES ARE AXIS-ALIGNED." << std::endl;

    // ENSURE THERE ARE AT LEAST TWO POINTS TO FORM AN EDGE
    if (boundary_points.size() < 2) {
       // std::cout << "NOT ENOUGH POINTS TO FORM EDGES." << std::endl;
        return false;
    }

    // ITERATE THROUGH EACH CONSECUTIVE PAIR OF BOUNDARY POINTS, INCLUDING THE EDGE FROM LAST TO FIRST
    for (size_t i = 0; i < boundary_points.size(); ++i) {
        const Point_2& p1 = boundary_points[i];
        const Point_2& p2 = boundary_points[(i + 1) % boundary_points.size()]; // WRAP AROUND TO FORM A CLOSED LOOP

        double x1 = CGAL::to_double(p1.x());
        double y1 = CGAL::to_double(p1.y());
        double x2 = CGAL::to_double(p2.x());
        double y2 = CGAL::to_double(p2.y());

        bool horizontal = std::abs(y1 - y2) < EPSILON;
        bool vertical = std::abs(x1 - x2) < EPSILON;

        // DEBUG PRINT: EDGE ALIGNMENT
        //std::cout << "EDGE FROM (" << x1 << ", " << y1 << ") TO (" << x2 << ", " << y2 << "): " << (horizontal ? "HORIZONTAL" : (vertical ? "VERTICAL" : "NOT AXIS-ALIGNED")) << std::endl;

        if (!horizontal && !vertical) {
            //std::cout << "FOUND NON-AXIS-ALIGNED EDGE." << std::endl;
            return false; // FOUND A NON-AXIS-ALIGNED EDGE
        }
    }

    //std::cout << "ALL BOUNDARY EDGES ARE AXIS-ALIGNED." << std::endl;
    return true; // ALL BOUNDARY EDGES ARE AXIS-ALIGNED
}

// FUNCTION TO CHECK IF CONSTRAINTS ARE CLOSED
bool are_constraints_closed(const std::vector<std::pair<int, int>>& constraints, int num_points) {
    if (constraints.empty()) {
        //std::cout << "NO CONSTRAINTS PRESENT." << std::endl;
        return false; // NO CONSTRAINTS TO FORM CLOSED LOOPS
    }

    // BUILD AN ADJACENCY LIST FROM THE CONSTRAINTS
    std::unordered_map<int, std::vector<int>> adjacency;
    for (const auto& constraint : constraints) {
        int start = constraint.first;
        int end = constraint.second;
        adjacency[start].push_back(end);
        adjacency[end].push_back(start);
    }

    // VERIFY THAT EVERY POINT INVOLVED HAS EXACTLY TWO NEIGHBORS
    for (const auto& [point, neighbors] : adjacency) {
        if (neighbors.size() != 2) {
            //std::cout << "POINT " << point << " DOES NOT HAVE DEGREE 2." << std::endl;
            return false; // POINT DOES NOT HAVE DEGREE 2, HENCE OPEN CONSTRAINT EXISTS
        }
    }

    // CHECK FOR CONNECTIVITY USING BFS TO ENSURE ALL CONSTRAINTS FORM A SINGLE LOOP
    std::unordered_set<int> visited;
    std::queue<int> q;

    // START BFS FROM THE FIRST CONSTRAINT'S START POINT
    int start_point = constraints[0].first;
    q.push(start_point);
    visited.insert(start_point);

    while (!q.empty()) {
        int current = q.front();
        q.pop();

        for (const auto& neighbor : adjacency[current]) {
            if (visited.find(neighbor) == visited.end()) {
                visited.insert(neighbor);
                q.push(neighbor);
            }
        }
    }

    // ENSURE ALL POINTS INVOLVED IN CONSTRAINTS HAVE BEEN VISITED
    for (const auto& [point, _] : adjacency) {
        if (visited.find(point) == visited.end()) {
            //std::cout << "POINT " << point << " WAS NOT VISITED IN BFS." << std::endl;
            return false; // DISCONNECTED COMPONENT FOUND
        }
    }

    //std::cout << "ALL CONSTRAINTS FORM CLOSED LOOPS." << std::endl;
    return true; // ALL CONSTRAINTS FORM CLOSED LOOPS
}

// FUNCTION TO CHECK IF A SINGLE CONSTRAINT IS AXIS-ALIGNED
bool is_axis_aligned(const std::pair<int, int>& constraint, const std::vector<Point_2>& points) {
    int start_idx = constraint.first;
    int end_idx = constraint.second;

    // VALIDATE POINT INDICES
    if (start_idx >= points.size() || end_idx >= points.size()) {
        //std::cout << "CONSTRAINT INDICES OUT OF RANGE: (" << start_idx << ", " << end_idx << ")." << std::endl;
        return false; // INVALID INDICES; CANNOT BE AXIS-ALIGNED
    }

    const Point_2& p1 = points[start_idx];
    const Point_2& p2 = points[end_idx];

    double x1 = CGAL::to_double(p1.x());
    double y1 = CGAL::to_double(p1.y());
    double x2 = CGAL::to_double(p2.x());
    double y2 = CGAL::to_double(p2.y());

    // DEFINE A SMALL EPSILON FOR FLOATING-POINT COMPARISON
    const double EPSILON = 1e-9;

    // CHECK FOR HORIZONTAL ALIGNMENT
    bool horizontal = std::abs(y1 - y2) < EPSILON;

    // CHECK FOR VERTICAL ALIGNMENT
    bool vertical = std::abs(x1 - x2) < EPSILON;

    // DEBUG PRINT: CONSTRAINT ALIGNMENT
    //std::cout << "CONSTRAINT FROM (" << x1 << ", " << y1 << ") TO (" << x2 << ", " << y2 << "): " << (horizontal ? "HORIZONTAL" : (vertical ? "VERTICAL" : "NOT AXIS-ALIGNED")) << std::endl;

    return horizontal || vertical;
}

// FUNCTION TO CHECK IF ALL CONSTRAINTS ARE AXIS-ALIGNED
bool are_all_constraints_axis_aligned(const std::vector<std::pair<int, int>>& constraints, const std::vector<Point_2>& points) {
    //std::cout << "CHECKING IF ALL CONSTRAINTS ARE AXIS-ALIGNED." << std::endl;
    for (const auto& constraint : constraints) {
        if (!is_axis_aligned(constraint, points)) {
            //std::cout << "FOUND A NON-AXIS-ALIGNED CONSTRAINT." << std::endl;
            return false; // FOUND A CONSTRAINT THAT IS NOT AXIS-ALIGNED
        }
    }
    //std::cout << "ALL CONSTRAINTS ARE AXIS-ALIGNED." << std::endl;
    return true; // ALL CONSTRAINTS ARE AXIS-ALIGNED
}

// FUNCTION TO DETERMINE THE CATEGORY OF THE PSLG
PSLGCategory determine_category(const std::vector<Point_2>& boundary_points, 
                                const std::vector<std::pair<int, int>>& additional_constraints) {
   // std::cout << "DETERMINING PSLG CATEGORY..." << std::endl;

    bool is_convex = is_boundary_convex(boundary_points);
    //std::cout << "IS CONVEX: " << (is_convex ? "TRUE" : "FALSE") << std::endl;

    if (is_convex) {
        if (additional_constraints.empty()) {
            //std::cout << "CATEGORY Α: ΚΥΡΤΟ BOUNDARY ΧΩΡΙΣ ΠΕΡΙΟΡΙΣΜΟΥΣ." << std::endl;
            return PSLGCategory::Convex_NoConstraints; // CATEGORY Α
        }

        bool closed_constraints = are_constraints_closed(additional_constraints, boundary_points.size());
        //std::cout << "CLOSED CONSTRAINTS: " << (closed_constraints ? "TRUE" : "FALSE") << std::endl;

        if (closed_constraints) {
            //std::cout << "CATEGORY Γ: ΚΥΡΤΟ BOUNDARY ΜΕ ΚΛΕΙΣΤΟΥΣ ΠΕΡΙΟΡΙΣΜΟΥΣ." << std::endl;
            return PSLGCategory::Convex_ClosedConstraints; // CATEGORY Γ
        } else {
            //std::cout << "CATEGORY Β: ΚΥΡΤΟ BOUNDARY ΜΕ ΑΝΟΙΧΤΟΥΣ ΠΕΡΙΟΡΙΣΜΟΥΣ." << std::endl;
            return PSLGCategory::Convex_OpenConstraints; // CATEGORY Β
        }
    } else {
        // CHECK IF ALL BOUNDARY EDGES ARE AXIS-ALIGNED
        bool all_boundary_axis_aligned = are_boundary_edges_axis_aligned(boundary_points);
        //std::cout << "ALL BOUNDARY AXIS-ALIGNED: " << (all_boundary_axis_aligned ? "TRUE" : "FALSE") << std::endl;

        if (all_boundary_axis_aligned) {
            //std::cout << "CATEGORY Δ: ΜΗ ΚΥΡΤΟ BOUNDARY ΜΕ ΕΥΘΥΓΡΑΜΜΑ ΤΜΗΜΑΤΑ ΠΑΡΑΛΛΕΛΑ ΣΤΟΥΣ ΆΞΟΝΑΣ ΧΩΡΙΣ ΠΕΡΙΟΡΙΣΜΟΥΣ." << std::endl;
            return PSLGCategory::NonConvex_AxisAligned; // CATEGORY Δ
        } else {
            //std::cout << "CATEGORY Ε: ΜΗ ΚΥΡΤΟ AΚΑΝΟΝΙΣΤΟ BOUNDARY." << std::endl;
            return PSLGCategory::NonConvex_Irregular; // CATEGORY Ε
        }
    }

    // SHOULD NEVER REACH HERE
   // std::cout << "UNKNOWN PSLG CATEGORY." << std::endl;
    return PSLGCategory::NonConvex_Irregular; // DEFAULT TO CATEGORY Ε
}

bool is_point_inside_boundary(const Point_2& point, const std::vector<Point_2>& boundary_points) { // REGION BOUNDARY
    Polygon_2 polygon(boundary_points.begin(), boundary_points.end()); 
    return polygon.bounded_side(point) == CGAL::ON_BOUNDED_SIDE;
}

bool is_non_obtuse(const CDT::Face_handle& face, int index) {
    // GET THE VERTICES OF THE TRIANGLE
    Point p0 = face->vertex((index + 1) % 3)->point();
    Point p1 = face->vertex((index + 2) % 3)->point();
    Point p2 = face->vertex(index)->point();

    // USE CGAL ANGLE FUNCTION TO CHECK IF THE ANGLE IS OBTUSE (AVOIDING ISSUES WITH COSINE RULE)
    CGAL::Angle angle_status = CGAL::angle(p0, p1, p2);

    // FROM DOCUMENTATION 
    return (angle_status != CGAL::OBTUSE);
}

int count_obtuse_triangles(CDT& cdt) {
    int obtuse_count = 0;

    // ITERATE OVER ALL FINITE FACES IN THE CDT
    for (CDT::Finite_faces_iterator fit = cdt.finite_faces_begin(); fit != cdt.finite_faces_end(); ++fit) {
        for (int i = 0; i < 3; ++i) {
            if (!is_non_obtuse(fit, i)) {
                ++obtuse_count;
                break; // MARK THE TRIANGLE AS OBTUSE AND BREAK
            }
        }
    }

    return obtuse_count;
}

std::vector<CDT::Face_handle> find_obtuse_triangles(const CDT& cdt) {
    std::vector<CDT::Face_handle> obtuse_faces;

    // ITERATE OVER ALL FINITE FACES IN THE CDT
    for (auto face = cdt.finite_faces_begin(); face != cdt.finite_faces_end(); ++face) {
        // CHECK IF THE FACE IS OBTUSE
        if (!is_non_obtuse(face, 0) || !is_non_obtuse(face, 1) || !is_non_obtuse(face, 2)) {
            obtuse_faces.push_back(face);
        }
    }

    return obtuse_faces;
}

bool is_convex_quad(CDT::Vertex_handle v1, CDT::Vertex_handle v2, CDT::Vertex_handle v3, CDT::Vertex_handle v4) {
    // CHECK ORIENTATIONS FOR CONVEXITY
    return CGAL::orientation(v1->point(), v2->point(), v3->point()) != CGAL::RIGHT_TURN &&
           CGAL::orientation(v2->point(), v3->point(), v4->point()) != CGAL::RIGHT_TURN &&
           CGAL::orientation(v3->point(), v4->point(), v1->point()) != CGAL::RIGHT_TURN &&
           CGAL::orientation(v4->point(), v1->point(), v2->point()) != CGAL::RIGHT_TURN;
}