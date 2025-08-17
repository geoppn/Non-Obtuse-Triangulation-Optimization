#include "include/json_parser.h"
#include <boost/json/src.hpp>
#include <fstream>
#include <iostream>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>

namespace json = boost::json; // USE THE BOOST JSON NAMESPACE [AS INSTRUCTED]

bool parse_json_input(const std::string& filename, InputData& data) { // MAIN FUNCTION TO PARSE THE JSON INPUT FILE
    std::ifstream input_file(filename);
    if (!input_file.is_open()) { // FILE HANDLING + ERROR HANDLING
        std::cerr << "Error: Cannot open file " << filename << std::endl;
        return false;
    }

    // READ THE ENTIRE FIRL
    std::string json_content((std::istreambuf_iterator<char>(input_file)),
                             std::istreambuf_iterator<char>());

    // PARSING SECTION:
    json::error_code ec;
    json::value jv = json::parse(json_content, ec); // PARSE THE JSON CONTENTS
    if (ec) { // ERROR HANDLING
        std::cerr << "Parsing error. " << ec.message() << std::endl;
        return false;
    }

    if (!jv.is_object()) {
        std::cerr << "Root object error." << std::endl;
        return false;
    }

    json::object obj = jv.as_object();  // CONVERSION TO OBJECT

    // INPUT FIELD EXTRACTION:
    // instance_uid
    if (obj.contains("instance_uid") && obj["instance_uid"].is_string()) { // CHECK IF THE FIELD EXISTS AND IS A STRING
        data.instance_uid = obj["instance_uid"].as_string().c_str(); // ASSIGN THE VALUE TO THE OBJ STRUCTURE
    } else { // ERROR HANDLING
        std::cerr << "'instance_uid' is missing or is of invalid format." << std::endl;
        return false;
    }

    // num_points
    if (obj.contains("num_points") && obj["num_points"].is_int64()) {
        data.num_points = static_cast<int>(obj["num_points"].as_int64());
    } else {
        std::cerr << "'num_points' is missing or is of invalid format." << std::endl;
        return false;
    }

    // points_x
    if (obj.contains("points_x") && obj["points_x"].is_array()) { // CHECK IF THE FIELD EXISTS AND IS AN ARRAY
        for (const auto& px : obj["points_x"].as_array()) { // ITERATE THROUGH THE ARRAY
            if (px.is_int64()) { // CHECK IF THE VALUE IS AN INTEGER
                data.points_x.emplace_back(static_cast<int>(px.as_int64()));
            } else {
                std::cerr << "'points_x' contents are of invalid format." << std::endl;
                return false;
            }
        }
    } else { 
        std::cerr << "'points_x' is missing or not an array." << std::endl;
        return false;
    }

    // points_y
    if (obj.contains("points_y") && obj["points_y"].is_array()) {
        for (const auto& py : obj["points_y"].as_array()) {
            if (py.is_int64()) {
                data.points_y.emplace_back(static_cast<int>(py.as_int64()));
            } else {
                std::cerr << "'points_y' is of invalid format." << std::endl;
                return false;
            }
        }
    } else { 
        std::cerr << "'points_y' is missing or not an array." << std::endl;
        return false;
    }

    // region_boundary
    if (obj.contains("region_boundary") && obj["region_boundary"].is_array()) { 
        for (const auto& rb : obj["region_boundary"].as_array()) {
            if (rb.is_int64()) {
                data.region_boundary.emplace_back(static_cast<int>(rb.as_int64()));
            } else {
                std::cerr << "'region_boundary' is of invalid format." << std::endl;
                return false;
            }
        }
    } else {
        std::cerr << "'region_boundary' is missing or not an array." << std::endl;
        return false;
    }

    // num_constraints
    if (obj.contains("num_constraints") && obj["num_constraints"].is_int64()) {
        data.num_constraints = static_cast<int>(obj["num_constraints"].as_int64());
    } else {
        std::cerr << "'num_constraints' is of invalid format." << std::endl;
        return false;
    }

    // additional_constraints
    if (obj.contains("additional_constraints") && obj["additional_constraints"].is_array()) { // CHECK IF THE FIELD EXISTS AND IS AN ARRAY
        for (const auto& constraint : obj["additional_constraints"].as_array()) { // ITERATE THROUGH THE ARRAY
            if (constraint.is_array() && constraint.as_array().size() == 2) { // CHECK IF THE VALUE IS AN ARRAY OF SIZE 2
                const auto& first = constraint.as_array()[0]; // EXTRACT THE TWO VALUES
                const auto& second = constraint.as_array()[1];
                if (first.is_int64() && second.is_int64()) { // CHECK IF THE VALUES ARE INTEGERS [VALID]
                    data.additional_constraints.emplace_back( // ADD THE VALUES TO THE OBJ STRUCTURE
                        static_cast<int>(first.as_int64()),
                        static_cast<int>(second.as_int64()) 
                    );
                } else { // ERROR HANDLING
                    std::cerr << "'additional_constraints' is of invalid format." << std::endl;
                    return false;
                }
            } else {
                std::cerr << "Each 'additional_constraints' entry must be an array of two integers." << std::endl;
                return false;
            }
        }
    } else {
        std::cerr << "Error: 'additional_constraints' is missing or not an array." << std::endl;
        return false;
    }
    // method
    if (obj.contains("method") && obj["method"].is_string()) {
        data.method = std::string(obj["method"].as_string().c_str());
    } else {
        std::cerr << "'method' is missing or not a valid string." << std::endl;
        return false;
    }

    // parameters
    if (obj.contains("parameters") && obj["parameters"].is_object()) { // CHECK IF THE FIELD EXISTS AND IS AN OBJECT
        std::stringstream ss; // CREATE A STRINGSTREAM FOR THE NESTED JSON
        ss << obj["parameters"]; // ASSIGN THE VALUE TO THE STRINGSTREAM
        boost::property_tree::read_json(ss, data.parameters); // READ THE JSON STRINGSTREAM INTO THE PARAMETERS STRUCTURE
    } else {
        std::cerr << "'parameters' is missing or not an JSON object." << std::endl;
        return false;
    }

    // delaunay
    if (obj.contains("delaunay") && obj["delaunay"].is_bool()) {
        data.delaunay = obj["delaunay"].as_bool();
    } else {
        std::cerr << "'delaunay' is missing or not a boolean." << std::endl;
        return false;
    }

    return true;
}