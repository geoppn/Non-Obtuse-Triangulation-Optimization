# Non-Obtuse Triangulation Optimization

This project implements algorithms for generating non-obtuse triangulations of planar regions using constrained Delaunay triangulation (CDT) and various optimization methods. It supports input via JSON and outputs results in JSON format.
\\ The project was build over three assignments and a full theoretical analysis of it was conducted alongside experimental research with hundreds of examples to determine the best methods for every graph category.
## Features

- **Input Parsing:** Reads problem instances from JSON files ([assignment3/json_parser.cpp](assignment3/json_parser.cpp), [`parse_json_input`](assignment3/json_parser.cpp)).
- **Triangulation:** Constructs constrained Delaunay triangulations ([assignment3/include/custom_CDT.h](assignment3/include/custom_CDT.h)).
- **Optimization Algorithms:**
  - Local Search ([`local_search_optimization`](assignment3/optimization_methods.cpp))
  - Simulated Annealing ([`simulated_annealing_optimization`](assignment3/optimization_methods.cpp))
  - Ant Colony Optimization ([`ant_colony_optimization`](assignment3/optimization_methods.cpp))
- **Steiner Point Insertion:** Multiple strategies for reducing obtuse triangles ([`add_steiner_points`](assignment3/steiner_algorithms.cpp)).
- **Output:** Generates solution JSON files with triangulation, Steiner points, and statistics ([`generate_json_output`](assignment3/reduce_obtuse_triangles.cpp)).

## Build Instructions

1. **Dependencies:**  
   - [CGAL](https://www.cgal.org/)
   - [Boost](https://www.boost.org/)



## File Structure

- `main.cpp` — Entry point, handles input/output.
- `json_parser.cpp` / `include/json_parser.h` — JSON input parsing.
- `reduce_obtuse_triangles.cpp` / `include/reduce_obtuse_triangles.h` — Main triangulation logic.
- `optimization_methods.cpp` / `include/optimization_methods.h` — Optimization algorithms.
- `steiner_algorithms.cpp` / `include/steiner_algorithms.h` — Steiner point strategies.
- `helper_functions.cpp` / `include/helper_functions.h` — Utility functions.
- `include/custom_CDT.h` — Custom CDT implementation.

## Example Input

```json
{
  "instance_uid": "example1",
  "num_points": 5,
  "points_x": [0, 10, 10, 0, 5],
  "points_y": [0, 0, 10, 10, 5],
  "region_boundary": [0, 1, 2, 3, 4],
  "num_constraints": 0,
  "additional_constraints": [],
  "method": "ant_colony",
  "parameters": {
    "L": "100",
    "kappa": "10",
    "alpha": "2.0",
    "beta": "5.0",
    "xi": "1.0",
    "psi": "1.0",
    "lambda": "0.1"
  },
  "delaunay": true
}
```

