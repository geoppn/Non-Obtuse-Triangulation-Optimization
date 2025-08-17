#ifndef JSON_PARSER_H
#define JSON_PARSER_H

#include <string>
#include <vector>
#include <utility>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>

struct InputData {
    std::string instance_uid;
    int num_points;
    std::vector<int> points_x;
    std::vector<int> points_y;
    std::vector<int> region_boundary;
    int num_constraints;
    std::vector<std::pair<int, int>> additional_constraints;
    std::string method; // erg 2
    boost::property_tree::ptree parameters; 
    bool delaunay;
};

// PARSES THE JSON INPUT FILE AND POPULATES THE INPUTDATA STRUCTURE.
// RETURNS TRUE ON SUCCESS, FALSE ON FAILURE.
bool parse_json_input(const std::string& filename, InputData& data);

#endif