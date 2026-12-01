#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "types.hpp"
#include <grlina/invariants/hilbert_function.hpp>
#include <grlina/invariants/hilbert_plot.hpp>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

int main(int argc, char** argv) {
    std::ostream report(std::cout.rdbuf());
    std::cout.rdbuf(std::cerr.rdbuf());
    try {
        if (argc != 3 && argc != 5 && argc != 7)
            throw std::invalid_argument("Usage: plot_input INPUT OUTPUT_PNG [X_LABEL Y_LABEL [RADIUS_MAX GRID_JSON]]");
        const auto start = std::chrono::steady_clock::now();
        stable_decomposition::Module input(argv[1], true);
        const auto degrees = graded_linalg::support_degrees(input);
        double xmax = 0;
        for (const auto& degree : degrees) {
            if (!std::isfinite(degree[0]) || !std::isfinite(degree[1]) || degree[0] < 0)
                throw std::invalid_argument("Expected finite radius/codensity grades");
            xmax = std::max(xmax, degree[0]);
        }
        xmax = xmax > 0 ? xmax * 1.05 : 1;
        if (argc == 7) {
            std::size_t used = 0;
            const std::string value(argv[5]);
            xmax = std::stod(value, &used);
            if (used != value.size() || !std::isfinite(xmax) || xmax <= 0)
                throw std::invalid_argument("RADIUS_MAX must be finite and positive");
        }
        const auto xs = graded_linalg::image_detail::uniform_axis(0.0, xmax, 1000);
        const auto ys = graded_linalg::image_detail::uniform_axis(-1.02, 0.02, 700);
        input.compute_projective_resolution();
        // Evaluate exactly at the pixels; avoid a potentially huge Cartesian
        // table on every critical grade of the largest presentations.
        const auto values = graded_linalg::euler_grid_r2(input.proj_res_, xs, ys);
        int maximum = 0;
        for (const auto& column : values) for (const auto value : column) {
            if (value < 0) throw std::runtime_error("Negative Hilbert dimension");
            maximum = std::max(maximum, value);
        }
        const auto png = graded_linalg::image_detail::heatmap_image(
            xs, ys, values, "", "Dimension", true, 1, maximum, graded_linalg::ColourMap::blue,
            argc >= 5 ? argv[3] : "", argc >= 5 ? argv[4] : "");
        const std::filesystem::path output(argv[2]);
        std::filesystem::create_directories(output.parent_path());
        graded_linalg::save_png(png, output.string());
        if (argc == 7) {
            std::ofstream data(argv[6]);
            data.exceptions(std::ios::failbit | std::ios::badbit);
            data << std::setprecision(17);
            const auto array = [&](const auto& entries) {
                data << '[';
                for (std::size_t i = 0; i < entries.size(); ++i) {
                    if (i) data << ',';
                    data << entries[i];
                }
                data << ']';
            };
            data << "{\"x\":"; array(xs);
            data << ",\"y\":"; array(ys);
            data << ",\"values\":[";
            for (std::size_t x = 0; x < values.size(); ++x) {
                if (x) data << ',';
                array(values[x]);
            }
            data << "]}\n";
        }
        report << std::setprecision(17)
               << "{\"radius_max\":" << xmax
               << ",\"sampled_max_dimension\":" << maximum
               << ",\"far_corner_dimension\":" << values.back().back()
               << ",\"resolution_maps\":" << input.proj_res_.size()
               << ",\"seconds\":" << std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - start).count() << "}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
