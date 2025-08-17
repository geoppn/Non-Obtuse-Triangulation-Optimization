#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/Triangulation_face_base_with_info_2.h>
#include <CGAL/Triangulation_data_structure_2.h>
#include <vector>
#include <tuple>
#include <cmath>
#include <random>
#include <map>
#include <thread>
#include <vector>
#include <mutex>
#include <iostream>
#include <atomic>
#include "steiner_algorithms.h"  // FOR STEINER POINT GLOBAL 
#include "include/custom_CDT.h"
#include "include/optimization_methods.h"
#include "include/steiner_algorithms.h"
#include "include/helper_functions.h"
#include <CGAL/Polygon_2.h>

// DEFINE THE RANDOMIZATION OCCURRED FLAG
bool randomization_occurred = false; // INITIALIZE FLAG TO FALSE

// PHEROMONE STRUCTURE
struct Pheromone {
    double vertex_projection;
    double circumcenter;
    double midpoint;
    double mean_adjacent;
};

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Triangulation_vertex_base_with_info_2<int, K> Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K> Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb> Tds;
typedef Custom_Constrained_Delaunay_triangulation_2<K, Tds, Itag> CDT; 
typedef CDT::Point Point;
typedef CDT::Vertex_handle Vertex_handle;
typedef CGAL::Polygon_2<K> Polygon_2;
typedef K::Point_2 Point_2;

// FUNCTION TO GENERATE A GAUSSIAN RANDOM POINT AROUND A GIVEN CENTROID
Point_2 generate_gaussian_point(const Point_2& centroid, double std_dev_x, double std_dev_y) {
    // INITIALIZE RANDOM NUMBER GENERATOR
    std::random_device rd;
    std::mt19937 gen(rd());
    std::normal_distribution<> dist_x(CGAL::to_double(centroid.x()), std_dev_x);
    std::normal_distribution<> dist_y(CGAL::to_double(centroid.y()), std_dev_y);

    // GENERATE AND RETURN THE RANDOM POINT
    return Point_2(dist_x(gen), dist_y(gen));
}


// FUNCTION TO PERFORM GAUSSIAN RANDOM INSERTION
void gaussian_random_insertion(CDT& cdt, const std::vector<Point_2>& boundary_points, double std_dev_x, double std_dev_y, int num_points = 3) {
    for (int i = 0; i < num_points; ++i) {
        // FIND ALL OBTUSE TRIANGLES
        std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);
        if (obtuse_faces.empty()) {
            break; // NO OBTUSE TRIANGLES FOUND, NO INSERTION NEEDED
        }

        // SELECT THE MOST OBTUSE TRIANGLE
        CDT::Face_handle selected_face = select_most_obtuse_triangle(obtuse_faces);

        // CALCULATE THE CENTROID OF THE SELECTED OBTUSE TRIANGLE
        Point_2 p0 = selected_face->vertex(0)->point();
        Point_2 p1 = selected_face->vertex(1)->point();
        Point_2 p2 = selected_face->vertex(2)->point();
        Point_2 centroid = CGAL::centroid(p0, p1, p2);

        // GENERATE A GAUSSIAN-DISTRIBUTED RANDOM POINT AROUND THE CENTROID
        Point_2 random_point = generate_gaussian_point(centroid, std_dev_x, std_dev_y);

        // CHECK IF THE RANDOM POINT IS INSIDE THE BOUNDARY
        if (!is_point_inside_boundary(random_point, boundary_points)) {
            continue; // POINT OUTSIDE BOUNDARY, SKIP INSERTION
        }

        // CREATE A TEMPORARY CDT TO EVALUATE THE INCLUSION
        CDT temp_cdt = cdt;
        CDT::Vertex_handle temp_vh = temp_cdt.insert(random_point);
        if (temp_vh == nullptr || !temp_cdt.is_valid()) {
            continue; // INVALID INSERTION, SKIP
        }

        // CALCULATE OBTUSE TRIANGLES BEFORE AND AFTER INSERTION
        int obtuse_before = count_obtuse_triangles(cdt);
        int obtuse_after = count_obtuse_triangles(temp_cdt);

        // CHECK IF INSERTION IMPROVES THE OBTUSE TRIANGLE COUNT
        if (obtuse_after < obtuse_before) {
            // ACCEPT THE INSERTION
            cdt = temp_cdt; // UPDATE THE ORIGINAL CDT WITH THE TEMPORARY CDT
            global_steiner_points.push_back(random_point); // ADD TO GLOBAL STEINER POINTS
            randomization_occurred = true; // SET FLAG TO TRUE

            // PRINT IMPROVEMENT DETAILS
            //std::cout << "RANDOMIZATION IMPROVEMENT:" << std::endl;
            //std::cout << "OBTUSE TRIANGLES BEFORE: " << obtuse_before << std::endl;
            //std::cout << "OBTUSE TRIANGLES AFTER: " << obtuse_after << std::endl;
            std::cout << "RANDOMIZATION IMPROVED BY: " << (obtuse_before - obtuse_after) << " OBTUSE TRIANGLES" << std::endl;
        } else {
            // DO NOT ACCEPT THE INSERTION
            //std::cout << "RANDOMIZATION INSERTION DID NOT IMPROVE OBTUSE TRIANGLES. INSERTION REJECTED." << std::endl;
        }
    }
}

double calculate_energy(CDT& cdt, double alpha, double beta) { // CALCULATE ENERGY BASED ON OBTUSE TRIANGLES AND STEINER POINTS
    int obtuse_count = count_obtuse_triangles(cdt);
    int steiner_count = global_steiner_points.size();
    return alpha * obtuse_count + beta * steiner_count;
}

// LOCAL SEARCH OPTIMIZATION FUNCTION WITH CONVERGENCE RATE TRACKING
void local_search_optimization(CDT& cdt, int L, const std::vector<Point_2>& boundary_points) {
    int iteration = 0;
    bool improved = true;
    int no_improvement_counter = 0;

    // INITIALIZE CONVERGENCE TRACKING VARIABLES
    double convergence_sum = 0.0;
    int total_insertions = 0;
    int previous_obtuse = count_obtuse_triangles(cdt);

    while (iteration < L && improved) {
        improved = false;

        // FIND ALL OBTUSE TRIANGLES
        std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

        for (auto face : obtuse_faces) { // FOR EACH OBTUSE TRIANGLE
            // GENERATE ALTERNATIVE STEINER POINTS
            std::vector<Point> alternative_points;

            // PROJECTION OF OBTUSE VERTEX ONTO LONGEST EDGE
            Point p0 = face->vertex(0)->point();
            Point p1 = face->vertex(1)->point();
            Point p2 = face->vertex(2)->point();
            Point obtuse_vertex, v1, v2;
            if (!is_non_obtuse(face, 0)) {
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
            K::FT dx = v2.x() - v1.x();
            K::FT dy = v2.y() - v1.y();
            K::FT t = ((obtuse_vertex.x() - v1.x()) * dx + (obtuse_vertex.y() - v1.y()) * dy) / (dx * dx + dy * dy);
            Point projection(v1.x() + t * dx, v1.y() + t * dy);
            alternative_points.push_back(projection);

            // CIRCUMCENTER OF OBTUSE TRIANGLE
            alternative_points.push_back(calculate_circumcenter(p0, p1, p2));

            // CENTROID OF OBTUSE TRIANGLE
            alternative_points.push_back(CGAL::centroid(p0, p1, p2));

            // MIDPOINT OF LONGEST EDGE
            double a = std::sqrt(CGAL::to_double(CGAL::squared_distance(p1, p2)));
            double b = std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p2)));
            double c_length = std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p1)));
            if (a >= b && a >= c_length) {
                alternative_points.push_back(CGAL::midpoint(p1, p2));
            } else if (b >= a && b >= c_length) {
                alternative_points.push_back(CGAL::midpoint(p0, p2));
            } else {
                alternative_points.push_back(CGAL::midpoint(p0, p1));
            }

            // MEAN POINT OF ADJACENT OBTUSE TRIANGLES
            double mean_x = 0.0, mean_y = 0.0;
            int count = 0;
            for (int i = 0; i < 3; ++i) {
                CDT::Face_handle neighbor = face->neighbor(i);
                if (!cdt.is_infinite(neighbor) && !is_non_obtuse(neighbor, cdt.mirror_index(face, i))) {
                    Point_2 p = neighbor->vertex(0)->point();
                    mean_x += CGAL::to_double(p.x());
                    mean_y += CGAL::to_double(p.y());
                    count++;
                }
            }
            if (count > 0) {
                alternative_points.push_back(Point(mean_x / count, mean_y / count));
            }

            // EVALUATE ALTERNATIVES
            Point best_point;
            int best_obtuse_count = count_obtuse_triangles(cdt);
            for (const auto& point : alternative_points) {
                // CHECK IF THE POINT IS INSIDE THE BOUNDARY
                if (!is_point_inside_boundary(Point_2(point.x(), point.y()), boundary_points)) {
                    continue;
                }

                CDT temp_cdt = cdt;
                temp_cdt.insert(point);
                int obtuse_count = count_obtuse_triangles(temp_cdt);
                if (obtuse_count < best_obtuse_count) {
                    best_obtuse_count = obtuse_count;
                    best_point = point;
                }
            }

            // SELECT THE BEST ALTERNATIVE
            if (best_obtuse_count < count_obtuse_triangles(cdt)) {
                cdt.insert(best_point, face);
                global_steiner_points.push_back(best_point);
                improved = true;

                // UPDATE CONVERGENCE METRICS
                total_insertions++;
                int current_obtuse = count_obtuse_triangles(cdt);
                if (total_insertions > 1) {
                    double p_n = std::log(static_cast<double>(current_obtuse) / previous_obtuse) 
                               / std::log(static_cast<double>(total_insertions) / (total_insertions - 1));
                    convergence_sum += p_n;
                }
                previous_obtuse = current_obtuse;
            }
        }

        iteration++;

        // CHECK IF IMPROVEMENT HAPPENED SO FAR
        if (improved) {
            no_improvement_counter = 0; // RESET THE COUNTER IF IMPROVEMENT HAPPENED
        } else {
            no_improvement_counter++; // INCREMENT THE COUNTER IF NO IMPROVEMENT

            if (no_improvement_counter >= 10) {
                // CALL RANDOM INSERTION AFTER 10 ITERATIONS WITHOUT IMPROVEMENT
                gaussian_random_insertion(cdt, boundary_points, 5.0, 5.0, 5);
                std::cout << "Εκτελέστηκε τυχαία εισαγωγή μετά από 10 επαναλήψεις χωρίς βελτίωση." << std::endl;
                
                no_improvement_counter = 0; // RESET COUNTER
            }
        }
    }

    // CHECK CONVERGENCE AND PERFORM RANDOMIZATION IF NEEDED
    if (count_obtuse_triangles(cdt) == 0) { // CHECK IF CONVERGENCE ACHIEVED
        double p_bar = 0.0;
        if (total_insertions > 1) {
            p_bar = convergence_sum / (total_insertions - 1); // CALCULATE AVERAGE CONVERGENCE RATE
        }
        std::cout << "AVERAGE CONVERGENCE RATE P_BAR: " << p_bar << std::endl;
    } else { // IF NOT CONVERGED, PERFORM RANDOMIZATION
        gaussian_random_insertion(cdt, boundary_points, 5.0, 5.0, 5); // PERFORM GAUSSIAN RANDOM INSERTION WITH EXAMPLE STANDARD DEVIATIONS
        if (count_obtuse_triangles(cdt) == 0) {
            //std::cout << "OPTIMIZATION DID NOT CONVERGE. ENERGY: " << calculate_energy(cdt, 5, 0.5) << std::endl;
        } else {
            double energy = calculate_energy(cdt, 2, 5);
            //std::cout << "OPTIMIZATION DID NOT CONVERGE. ENERGY: " << energy << std::endl;
        }
    }
}

// SA HELPER FUNCTIONS

bool metropolis_criterion(double delta_energy, double temperature, std::mt19937& gen) { // METROPOLIS CRITERION FOR ACCEPTING NEW STATE
    if (delta_energy < 0) {
        return true; // ACCEPT IF ENERGY DECREASES
    }
    double probability = std::exp(-delta_energy / temperature);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    return dis(gen) < probability; // ACCEPT WITH PROBABILITY OTHERWISE
}


// SIMULATED ANNEALING OPTIMIZATION FUNCTION WITH MULTITHREADING AND CONVERGENCE IMPROVEMENTS
void simulated_annealing_optimization(CDT& cdt, int L, double alpha, double beta, const std::vector<Point_2>& boundary_points) {
    double temperature = 1.0;
    double cooling_rate = 1.0 / L; // DEFINE A COOLING RATE BASED ON TOTAL ITERATIONS

    double current_energy = calculate_energy(cdt, alpha, beta);

    // INITIALIZE CONVERGENCE TRACKING VARIABLES
    double convergence_sum = 0.0;
    int total_insertions = 0;
    int previous_obtuse = count_obtuse_triangles(cdt);

    std::atomic<bool> converged(false); // ATOMIC FLAG TO TRACK CONVERGENCE

    // INITIALIZE RANDOM NUMBER GENERATOR ONCE
    std::random_device rd;
    std::mt19937 gen(rd()); // USE NON-FIXED SEED FOR RANDOM NUMBER GENERATOR

    // INITIALIZE MUTEXES FOR THREAD-SAFE OPERATIONS
    std::mutex cdt_mutex;
    std::mutex steiner_mutex;
    std::mutex metrics_mutex;

    // DETERMINE THE NUMBER OF THREADS TO USE
    int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 4; // DEFAULT TO 4 IF UNABLE TO DETECT

    // Initialize counters for iterations without decrease
    int no_decrease_iterations = 0;
    const int MAX_NO_DECREASE = 20; // Threshold for random insertion
    const int MAX_ITERATIONS_WITHOUT_DECREASE = 80; // Threshold to stop optimization

    // START THE ITERATION LOOP
    for (int iteration = 0; iteration < L && !converged.load(); ++iteration) {
        std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(cdt);

        // PRINT THE CURRENT ITERATION NUMBER AND STATISTICS
        // std::cout << "ITERATION " << (iteration + 1) << " OF " << L << std::endl;
        // std::cout << "CURRENT ENERGY: " << current_energy << std::endl;
        //std::cout << "NUMBER OF OBTUSE TRIANGLES: " << obtuse_faces.size() << std::endl;
        //std::cout << "TOTAL STEINER POINTS ADDED: " << total_insertions << std::endl;

        // CHECK IF THERE ARE NO OBTUSE TRIANGLES LEFT
        if (obtuse_faces.empty()) {
            converged.store(true);
            break;
        }

        // SPLIT OBTUSE_FACES INTO CHUNKS FOR EACH THREAD
        std::vector<std::vector<CDT::Face_handle>> face_chunks(num_threads);
        for (size_t i = 0; i < obtuse_faces.size(); ++i) {
            face_chunks[i % num_threads].push_back(obtuse_faces[i]);
        }

        // LAUNCH THREADS TO PROCESS EACH CHUNK
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) {
            threads.emplace_back([&, t]() {
                // EACH THREAD HAS ITS OWN RANDOM NUMBER GENERATOR
                std::mt19937 thread_gen(rd());

                for (auto face : face_chunks[t]) {
                    if (converged.load()) {
                        return; // EXIT IF ALREADY CONVERGED
                    }

                    if (face == nullptr || cdt.is_infinite(face)) { // VALIDATE FACE HANDLES
                        continue;
                    }

                    std::vector<Point_2> alternative_points;

                    // PROJECTION OF OBTUSE VERTEX ONTO LONGEST EDGE
                    Point_2 p0 = face->vertex(0)->point();
                    Point_2 p1 = face->vertex(1)->point();
                    Point_2 p2 = face->vertex(2)->point();
                    Point_2 obtuse_vertex, v1, v2;
                    if (!is_non_obtuse(face, 0)) {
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
                    K::FT dx = v2.x() - v1.x();
                    K::FT dy = v2.y() - v1.y();
                    if (dx * dx + dy * dy == 0) { // PREVENT DIVISION BY ZERO
                        continue;
                    }
                    K::FT t = ((obtuse_vertex.x() - v1.x()) * dx + (obtuse_vertex.y() - v1.y()) * dy) / (dx * dx + dy * dy);
                    Point_2 projection(v1.x() + t * dx, v1.y() + t * dy);
                    alternative_points.push_back(projection);

                    // CIRCUMCENTER OF OBTUSE TRIANGLE
                    alternative_points.push_back(calculate_circumcenter(p0, p1, p2));

                    // CENTROID OF OBTUSE TRIANGLE
                    alternative_points.push_back(CGAL::centroid(p0, p1, p2));

                    // MIDPOINT OF LONGEST EDGE
                    double a = std::sqrt(CGAL::to_double(CGAL::squared_distance(p1, p2)));
                    double b = std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p2)));
                    double c_length = std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p1)));
                    if (a >= b && a >= c_length) {
                        alternative_points.push_back(CGAL::midpoint(p1, p2));
                    } else if (b >= a && b >= c_length) {
                        alternative_points.push_back(CGAL::midpoint(p0, p2));
                    } else {
                        alternative_points.push_back(CGAL::midpoint(p0, p1));
                    }

                    // MEAN POINT OF ADJACENT OBTUSE TRIANGLES
                    double mean_x = 0.0, mean_y = 0.0;
                    int count = 0;
                    for (int i = 0; i < 3; ++i) {
                        CDT::Face_handle neighbor = face->neighbor(i);
                        if (neighbor == nullptr || cdt.is_infinite(neighbor)) { // VALIDATE NEIGHBOR FACES
                            continue;
                        }
                        if (!is_non_obtuse(neighbor, cdt.mirror_index(face, i))) {
                            Point_2 p = neighbor->vertex(0)->point();
                            mean_x += CGAL::to_double(p.x());
                            mean_y += CGAL::to_double(p.y());
                            count++;
                        }
                    }
                    if (count > 0) {
                        alternative_points.emplace_back(mean_x / count, mean_y / count);
                    }

                    // FILTER ALTERNATIVE POINTS TO ENSURE THEY ARE WITHIN THE BOUNDARY
                    std::vector<Point_2> valid_alternative_points;
                    for (const auto& point : alternative_points) {
                        if (is_point_inside_boundary(point, boundary_points)) {
                            valid_alternative_points.push_back(point);
                        }
                    }

                    if (valid_alternative_points.empty()) {
                        continue; // NO VALID POINTS, CONTINUE TO NEXT FACE
                    }

                    std::uniform_int_distribution<> dis(0, valid_alternative_points.size() - 1);
                    int random_index = dis(thread_gen);
                    Point_2 selected_point = valid_alternative_points[random_index];

                    try {
                        // CREATE A TEMPORARY CDT TO TEST THE INSERTION
                        CDT temp_cdt;
                        {
                            std::lock_guard<std::mutex> lock(cdt_mutex);
                            temp_cdt = cdt;
                        }
                        Vertex_handle temp_vh = temp_cdt.insert(selected_point);

                        if (temp_vh == nullptr || !temp_cdt.is_valid()) { // VALIDATE VERTEX HANDLES
                            std::cerr << "INVALID TEMPORARY INSERTION FOR POINT: (" 
                                      << selected_point.x() << ", " << selected_point.y() << ")" << std::endl;
                            continue;
                        }

                        double temp_energy = calculate_energy(temp_cdt, alpha, beta);
                        double delta_energy = temp_energy - current_energy;

                        // GET THE NUMBER OF OBTUSE TRIANGLES AFTER INSERTION
                        int new_obtuse = count_obtuse_triangles(temp_cdt);
                        int delta_obtuse = previous_obtuse - new_obtuse;

                        // ONLY ACCEPT THE INSERTION IF IT DECREASES THE NUMBER OF OBTUSE TRIANGLES
                        if (delta_obtuse > 0) { // IF THE NUMBER OF OBTUSE TRIANGLES HAS DECREASED
                            {
                                std::lock_guard<std::mutex> lock(cdt_mutex);
                                Vertex_handle vh = cdt.insert(selected_point);

                                if (vh == nullptr || !cdt.is_valid()) { // FINAL VALIDATION
                                    std::cerr << "INVALID FINAL INSERTION FOR POINT: (" 
                                              << selected_point.x() << ", " << selected_point.y() << ")" << std::endl;
                                    continue;
                                }
                            }

                            {
                                std::lock_guard<std::mutex> lock(steiner_mutex);
                                global_steiner_points.push_back(selected_point);
                            }

                            {
                                std::lock_guard<std::mutex> lock(metrics_mutex);
                                // ONLY UPDATE ENERGY AND METRICS IF INSERTION IS SUCCESSFUL
                                current_energy = temp_energy;
                                total_insertions++;
                                convergence_sum += std::log(static_cast<double>(new_obtuse) / previous_obtuse) 
                                                   / std::log(static_cast<double>(total_insertions) / (total_insertions - 1));
                                previous_obtuse = new_obtuse;
                            }
                        }
                    } catch (const CGAL::Precondition_exception& e) {
                        //std::cerr << "CGAL PRECONDITION EXCEPTION: " << e.what() << " FOR POINT: (" << selected_point.x() << ", " << selected_point.y() << ")" << std::endl;
                        continue; // SKIP TO THE NEXT POINT ON EXCEPTION
                    } catch (const std::exception& e) {
                        // std::cerr << "EXCEPTION DURING INSERTION: " << e.what() << " FOR POINT: (" << selected_point.x() << ", " << selected_point.y() << ")" << std::endl;
                        continue; // SKIP TO THE NEXT POINT ON EXCEPTION
                    }

                } 
            }); 
        } 

        // JOIN ALL THREADS
        for (auto& th : threads) {
            if (th.joinable()) {
                th.join();
            }
        }

        // Update the number of obtuse triangles after this iteration
        int current_obtuse = count_obtuse_triangles(cdt);
        if (current_obtuse < previous_obtuse) {
            // Decrease detected
            no_decrease_iterations = 0;
        } else {
            // No decrease
            no_decrease_iterations++;
        }

        // Check if no decrease has occurred for MAX_NO_DECREASE iterations
        if (no_decrease_iterations >= MAX_NO_DECREASE) {
            // Perform Gaussian random insertion
            gaussian_random_insertion(cdt, boundary_points, 5.0, 5.0, 5);
            no_decrease_iterations = 0; // Reset the counter after insertion
            // std::cout << "Performed Gaussian random insertion after " << MAX_NO_DECREASE << " iterations with no decrease." << std::endl;
        }

        // Check if no decrease has occurred for MAX_ITERATIONS_WITHOUT_DECREASE iterations
        if (no_decrease_iterations >= MAX_ITERATIONS_WITHOUT_DECREASE) {
            // Stop the optimization process
            std::cout << "No decrease detected in " << MAX_ITERATIONS_WITHOUT_DECREASE << " consecutive iterations. Stopping optimization." << std::endl;
            break;
        }

        // COOL DOWN THE TEMPERATURE
        temperature -= cooling_rate;
    } 

    // CHECK CONVERGENCE AND PERFORM RANDOMIZATION IF NEEDED
    if (count_obtuse_triangles(cdt) == 0) { // CHECK IF CONVERGENCE ACHIEVED
        double p_bar = 0.0;
        if (total_insertions > 1) {
            p_bar = convergence_sum / (total_insertions - 1); // CALCULATE AVERAGE CONVERGENCE RATE
        }
        std::cout << "AVERAGE CONVERGENCE RATE P_BAR: " << p_bar << std::endl;
    } else { // IF NOT CONVERGED, PERFORM RANDOMIZATION
        double energy = calculate_energy(cdt, 2, 5);
        std::cout << "OPTIMIZATION DID NOT CONVERGE. ENERGY: " << energy << std::endl;
    }
} 

static Pheromone initialize_pheromones(double tau0 = 1.0) { // INITIALIZE PHEROMONES
    return Pheromone{tau0, tau0, tau0, tau0};
}

// ANT COLONY OPTIMIZATION FUNCTION WITH CONVERGENCE RATE TRACKING AND EARLY TERMINATION
void ant_colony_optimization(CDT& cdt, int L, int kappa, double alpha, double beta, double xi, double psi, double lambda, const std::vector<Point_2>& boundary_points) {
    // INITIALIZE PHEROMONES
    Pheromone pheromones = initialize_pheromones();
    
    // INITIALIZE "GLOBAL" BEST TRIANGULATION
    CDT best_cdt = cdt;
    int best_obtuse_count = count_obtuse_triangles(cdt);
    std::vector<Point> best_steiner_points = global_steiner_points;

    // INITIALIZE CONVERGENCE TRACKING VARIABLES
    double convergence_sum = 0.0;
    int total_insertions = 0;
    int previous_obtuse = best_obtuse_count;

    // INITIALIZE NO IMPROVEMENT COUNTER
    int no_change_iterations = 0;

    // RNG INITIALIZATION
    std::random_device rd;
    std::mt19937 gen(rd());

    for (int cycle = 0; cycle < L; ++cycle) { // FOR EACH CYCLE
        // TEMPORARY PHEROMONES FOR THIS CYCLE
        Pheromone delta_pheromones = Pheromone{0.0, 0.0, 0.0, 0.0};

        // VARIABLES TO TRACK THE BEST INSERTION IN THIS CYCLE
        CDT best_cycle_cdt = cdt;
        int best_cycle_obtuse = previous_obtuse;
        Point best_selected_point;
        std::string best_method;
        bool insertion_found = false;

        for (int ant = 0; ant < kappa; ++ant) { // FOR EACH ANT
            CDT current_cdt = cdt;
            std::vector<Point> local_steiner_points; 

            // FIND ALL OBTUSE TRIANGLES IN CURRENT CDT
            std::vector<CDT::Face_handle> obtuse_faces = find_obtuse_triangles(current_cdt);
            if (obtuse_faces.empty()) {
                continue; // NO OBTUSE TRIANGLES FOUND, SKIP TO NEXT ANT
            }

            // SELECT A RANDOM OBTUSE TRIANGLE FOR THE CURRENT ANT
            std::uniform_int_distribution<> face_dis(0, obtuse_faces.size() - 1); // USING UNIFORM DISTRIBUTION
            CDT::Face_handle selected_face = obtuse_faces[face_dis(gen)]; // SELECTED FACE

            // CALCULATE RHO (TRIANGLE OBTUSENESS)
            Point_2 p0 = selected_face->vertex(0)->point();
            Point_2 p1 = selected_face->vertex(1)->point();
            Point_2 p2 = selected_face->vertex(2)->point();
            
            // CALCULATE CIRCUMRADIUS
            CGAL::Exact_predicates_exact_constructions_kernel::Circle_2 circumcircle(p0, p1, p2);
            double R = std::sqrt(CGAL::to_double(circumcircle.squared_radius()));

            // CALCULATE SIDE LENGTHS
            double a = std::sqrt(CGAL::to_double(CGAL::squared_distance(p1, p2)));
            double b = std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p2)));
            double c = std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p1)));
            double longest = std::max({a, b, c}); // LONGEST SIDE

            // USE HERON'S FORMULA TO CALCULATE AREA
            double s = (a + b + c) / 2.0;
            double area = std::sqrt(s * (s - a) * (s - b) * (s - c));

            // CALCULATE HEIGHT FROM THE LONGEST SIDE
            double height = (2.0 * area) / longest;

            double rho = R / height; // FINAL RHO (TRIANGLE OBTUSENESS)

            // INITIALIZE HEURISTIC INFORMATION
            double eta_vertex_projection = std::max(0.0, (rho - 1.0) / rho);  // FOR RHO > 1
            double eta_circumcenter = 0.0; // INITIALIZE CIRCUMCENTER HEURISTIC
            if (rho >= 1.0 && rho <= 2.0) {  // IF RHO BETWEEN 1 AND 2
                eta_circumcenter = rho / (2.0 + rho); // FOR MODERATE OBTUSE TRIANGLES
            }
            
            double eta_midpoint = std::max(0.0, (3.0 - 2.0 * rho) / 3.0);  // MIDPOINT OF THE LONGEST EDGE HEURISTIC FOR RHO < 1
            
            double eta_mean_adjacent = 0.0; // MEAN OF ADJACENT OBTUSE TRIANGLES HEURISTIC
            int obtuse_neighbor_count = 0;
            for (int i = 0; i < 3; ++i) {  
                CDT::Face_handle neighbor = selected_face->neighbor(i); // CHECK IF ADJACENT TRIANGLE IS OBTUSE
                if (!current_cdt.is_infinite(neighbor)) { 
                    int mirror_idx = current_cdt.mirror_index(selected_face, i); 
                    if (!is_non_obtuse(neighbor, mirror_idx)) {
                        obtuse_neighbor_count++;
                    }
                }
            }
            if (obtuse_neighbor_count >= 2) { // IF THERE ARE >= 2 OBTUSE NEIGHBORS
                eta_mean_adjacent = 1.0; // SET TO 1
            }

            // CALCULATE TOTAL ETA (SUM OF ALL HEURISTICS)
            double total_eta = eta_vertex_projection + eta_circumcenter + eta_midpoint + eta_mean_adjacent;
            if (total_eta == 0.0) {
                continue; // INVALID HEURISTICS, SKIP TO NEXT ANT
            }

            // CALCULATE NUMERATOR FOR EACH STEINER POINT METHOD
            double num_vertex_projection = std::pow(pheromones.vertex_projection, xi) * std::pow(eta_vertex_projection, psi); // τ_sp^χ * η_sp^ψ
            double num_circumcenter = std::pow(pheromones.circumcenter, xi) * std::pow(eta_circumcenter, psi);
            double num_midpoint = std::pow(pheromones.midpoint, xi) * std::pow(eta_midpoint, psi);
            double num_mean_adjacent = std::pow(pheromones.mean_adjacent, xi) * std::pow(eta_mean_adjacent, psi);

            // CALCULATE DENOMINATOR Σ_(i∈OPTIONS) (τ_i^χ * η_i^ψ)
            double denominator = num_vertex_projection + num_circumcenter + num_midpoint + num_mean_adjacent;

            // CALCULATE PROBABILITIES
            double prob_vertex_projection = num_vertex_projection / denominator;
            double prob_circumcenter = num_circumcenter / denominator;
            double prob_midpoint = num_midpoint / denominator;
            double prob_mean_adjacent = num_mean_adjacent / denominator;

            // CREATE DISCRETE DISTRIBUTION BASED ON PROBABILITIES
            std::discrete_distribution<> action_dis({
                prob_vertex_projection, 
                prob_circumcenter, 
                prob_midpoint, 
                prob_mean_adjacent
            });
            int action = action_dis(gen); // SELECT CHOSEN ACTION

            // SELECT AND CALCULATE STEINER POINT BASED ON ACTION
            Point selected_point; // POINT TO BE CALCULATED
            std::string method; // METHOD FOR PHEROMONE UPDATE 
            switch(action) {
                case 0:
                    // VERTEX PROJECTION
                    if (a >= b && a >= c) {
                        selected_point = p0;
                    } else if (b >= a && b >= c) {
                        selected_point = p1;
                    } else {
                        selected_point = p2;
                    }
                    method = "vertex_projection";
                    break;
                case 1:
                    // CIRCUMCENTER
                    selected_point = CGAL::circumcenter(p0, p1, p2);
                    method = "circumcenter";
                    break;
                case 2:
                    // MIDPOINT OF LONGEST EDGE
                    if (a >= b && a >= c) {
                        selected_point = CGAL::midpoint(p1, p2);
                    } else if (b >= a && b >= c) {
                        selected_point = CGAL::midpoint(p0, p2);
                    } else {
                        selected_point = CGAL::midpoint(p0, p1);
                    }
                    method = "midpoint";
                    break;
                case 3:
                    // MEAN OF ADJACENT OBTUSE TRIANGLES
                    selected_point = CGAL::centroid(p0, p1, p2);
                    method = "mean_adjacent";
                    break;
                default:
                    continue; // INVALID ACTION, SKIP TO NEXT ANT
            }

            // CHECK IF THE POINT IS INSIDE THE BOUNDARY
            if (!is_point_inside_boundary(Point_2(selected_point.x(), selected_point.y()), boundary_points)) {
                continue; // POINT OUTSIDE BOUNDARY, SKIP TO NEXT ANT
            }

            // PRE-INSERTION BACKUP
            CDT backup_cdt = current_cdt;

            // INSERT THE SELECTED POINT INTO THE TRIANGULATION
            Vertex_handle vh = current_cdt.insert(selected_point, selected_face);
            if (vh == nullptr || !current_cdt.is_valid()) {
                current_cdt = backup_cdt; // INVALID INSERTION, REVERT TO BACKUP
                continue;
            }

            // ADD THE INSERTED POINT TO LOCAL STEINER POINTS
            local_steiner_points.push_back(selected_point);

            // EVALUATE NEW TRIANGULATION
            int new_obtuse_count = count_obtuse_triangles(current_cdt);

            // CALCULATE ENERGY USING EXISTING FUNCTION
            double new_energy = calculate_energy(current_cdt, alpha, beta); // CALCULATE NEW ENERGY TO DETERMINE PHEROMONE REINFORCEMENT
            double current_energy = calculate_energy(cdt, alpha, beta); // CURRENT ENERGY
            double delta_energy = new_energy - current_energy; // DELTA ENERGY (NEW - CURRENT) [DECIDES IF IT IMPROVED THE TRIANGULATION]

            // METROPOLIS CRITERION TO DECIDE IF THE CHANGE IS ACCEPTED
            if (metropolis_criterion(delta_energy, 1.0, gen)) {
                // REINFORCE PHEROMONES
                double reinforcement = 1.0 / (1.0 + alpha * new_obtuse_count + beta * static_cast<double>(local_steiner_points.size())); // SLIDES FORMULA
                
                // ADJUST ACCORDING TO METHOD
                if (method == "vertex_projection") {
                    delta_pheromones.vertex_projection += reinforcement;
                } else if (method == "circumcenter") {
                    delta_pheromones.circumcenter += reinforcement;
                } else if (method == "midpoint") {
                    delta_pheromones.midpoint += reinforcement;
                } else if (method == "mean_adjacent") {
                    delta_pheromones.mean_adjacent += reinforcement;
                }

                // UPDATE BEST TRIANGULATION IF IMPROVED
                if (new_obtuse_count < best_obtuse_count) {
                    best_cdt = current_cdt;
                    best_obtuse_count = new_obtuse_count;
                    best_steiner_points = local_steiner_points;
                    best_selected_point = selected_point; // FIXED ASSIGNMENT OF BEST_SELECTED_POINT

                    // RESET NO IMPROVEMENT COUNTER
                    no_change_iterations = 0;

                    // UPDATE CONVERGENCE METRICS
                    total_insertions++;
                    if (total_insertions > 1) {
                        double p_n = std::log(static_cast<double>(best_obtuse_count) / previous_obtuse) 
                                   / std::log(static_cast<double>(total_insertions + 1) / static_cast<double>(total_insertions));
                        convergence_sum += p_n;
                    }
                    previous_obtuse = best_obtuse_count;
                    insertion_found = true; // MARK THAT AN INSERTION HAS BEEN FOUND
                }
            } else {
                // REVERT IF THE CHANGE WAS NOT ACCEPTED
                current_cdt = backup_cdt;
                no_change_iterations++; // INCREMENT NO IMPROVEMENT COUNTER
            }
        }

        // IF AN INSERTION WAS FOUND, APPLY THE BEST INSERTION TO THE MAIN CDT
        if (insertion_found) {
            cdt = best_cdt;
            global_steiner_points.push_back(best_selected_point); // ENSURE BEST_SELECTED_POINT IS CORRECTLY ASSIGNED
        } else {
            no_change_iterations++; // INCREMENT NO IMPROVEMENT COUNTER IF NO INSERTION WAS FOUND
        }

        // APPLY EVAPORATION TO PHEROMONES
        pheromones.vertex_projection = (1.0 - lambda) * pheromones.vertex_projection + delta_pheromones.vertex_projection;
        pheromones.circumcenter = (1.0 - lambda) * pheromones.circumcenter + delta_pheromones.circumcenter;
        pheromones.midpoint = (1.0 - lambda) * pheromones.midpoint + delta_pheromones.midpoint;
        pheromones.mean_adjacent = (1.0 - lambda) * pheromones.mean_adjacent + delta_pheromones.mean_adjacent;

        // CHECK FOR GAUSSIAN INSERTION AFTER 10 NO IMPROVEMENT ITERATIONS
        if (no_change_iterations == 10) { // IF NO IMPROVEMENT FOR 10 ITERATIONS
            gaussian_random_insertion(cdt, boundary_points, 5.0, 5.0, 5); // STRATEGIC GAUSSIAN INSERTION
        }

        // TERMINATE EARLY IF NO IMPROVEMENT FOR 100 ITERATIONS
        if (no_change_iterations >= 100) { // IF NO IMPROVEMENT FOR 100 ITERATIONS
            // std::cout << "NO IMPROVEMENT IN 100 ITERATIONS. TERMINATING OPTIMIZATION." << std::endl;
            break; // STOP THE OPTIMIZATION PROCESS
        }

        // ADDITIONAL RANDOMIZATION LOGIC INSIDE ACO
        if (cycle % 10 == 0 && cycle != 0) { // EVERY 10 CYCLES
            gaussian_random_insertion(cdt, boundary_points, 5.0, 5.0, 5); // STRATEGIC GAUSSIAN INSERTION TO AVOID LOCAL MINIMA
        }

        // DEBUG PRINTS WITH OBTUSE TRIANGLE COUNTER
        // std::cout << "CYCLE " << cycle + 1 << "/" << L 
        //           << " | BEST OBTUSE TRIANGLES: " << best_obtuse_count
        //           << " | PHEROMONES: VP=" << pheromones.vertex_projection 
        //           << ", CC=" << pheromones.circumcenter 
        //           << ", MP=" << pheromones.midpoint 
        //           << ", MA=" << pheromones.mean_adjacent 
        //           << " | STEINER POINTS ADDED: " << global_steiner_points.size() << std::endl;

        // EARLY TERMINATION IF ALL OBTUSE TRIANGLES ARE ELIMINATED
        if (best_obtuse_count == 0) { // CONVERGED
            std::cout << "ALL OBTUSE TRIANGLES HAVE BEEN ELIMINATED. TERMINATING OPTIMIZATION EARLY." << std::endl;
            break; // STOP THE OPTIMIZATION PROCESS
        }
    }

    // COMPUTE AND PRINT AVERAGE CONVERGENCE RATE OR ENERGY
    if (best_obtuse_count == 0) { // CONVERGED
        if (total_insertions > 1) {
            double p_bar = convergence_sum / static_cast<double>(total_insertions - 1);
            std::cout << "AVERAGE CONVERGENCE RATE P_BAR: " << p_bar << std::endl;
        } else {
            std::cout << "AVERAGE CONVERGENCE RATE P_BAR: UNDEFINED (INSUFFICIENT INSERTIONS)" << std::endl;
        }
    } else { // DID NOT CONVERGE
        double energy = calculate_energy(cdt, alpha, beta);
        std::cout << "OPTIMIZATION DID NOT CONVERGE. ENERGY: " << energy << std::endl;
    }

}