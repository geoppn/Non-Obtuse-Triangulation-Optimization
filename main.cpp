#include <iostream>
#include "include/reduce_obtuse_triangles.h"
#include "include/json_parser.h"

int main(int argc, char* argv[]) {
    // JSON PARSING/ INPUT HANDLING
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " -i <input_json_file> -o <output_json_file>\n"; // NEW ERG2 FORMAT
        return 1;
    }

    std::string input_file;
    std::string output_file;

    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "-i" && i + 1 < argc) { // INPUT FILE
            input_file = argv[++i];
        } else if (std::string(argv[i]) == "-o" && i + 1 < argc) { // OUTPUT FILE
            output_file = argv[++i];
        } else {
            std::cerr << "Invalid arguments.\n";
            return 1;
        }
    }

    // INITIALIZE THE JSON STRUCTURE TO AVOID CONFLICT
    InputData json_content = {
        "",  // instance_uid
        0,   // num_points
        {},  // points_x
        {},  // points_y
        {},  // region_boundary
        0,   // num_constraints
        {},  // additional_constraints
        "",  // method
        {},  // parameters
        false // delaunay
    };

    // USE OUR JSON_PARSER FUNCTION TO PARSE THE JSON FILE
    bool success = parse_json_input(input_file, json_content);  // STATUS BOOL VARIABLE

    if (!success) { // ERROR HANDLING
        std::cerr << "Failed to parse JSON file: " << argv[1] << "\n";
        return 1;
    }

    // CONVERT THE ADDITIONAL CONSTRAINTS TO A VECTOR OF VECTORS (PAIRS WILL CAUSE ISSUES)
    std::vector<std::vector<int>> additional_constraints_converted;
    for (const auto& constraint : json_content.additional_constraints) {
        additional_constraints_converted.push_back({constraint.first, constraint.second});
    }

    // CALL THE MAIN FUNCTION TO CREATE THE NON-OBTUSE TRIANGULATION
    create_non_obtuse_triangulation(
        json_content.instance_uid,
        json_content.num_points,
        json_content.points_x,
        json_content.points_y,
        json_content.region_boundary,
        json_content.num_constraints,
        additional_constraints_converted,
        json_content.method,
        json_content.parameters,
        output_file,
        json_content.delaunay
    );

    return 0;
}