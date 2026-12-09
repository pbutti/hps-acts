#pragma once
// Shared helpers of the mapper tests (Boost.Test). Command-line options come after "--":
//   test_xxx -- --geometry file.json --hits file.jsonl --slcio file.slcio --events N
#include <boost/test/unit_test.hpp>

#include <Acts/Definitions/Algebra.hpp>

#include <nlohmann/json.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numbers>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

/// |a - b| <= tol, printing both values on failure
#define HPSACTS_CHECK_ABS(a, b, tol)                                                                    \
  BOOST_TEST(std::abs(static_cast<double>(a) - static_cast<double>(b)) <= (tol),                        \
             #a " = " << (a) << " vs " #b " = " << (b) << " (abs tol " << (tol) << ")")

namespace hpsacts::test {

/// Value of "--name value" on the command line, or `def`.
inline std::string option(const std::string& name, const std::string& def = "") {
  auto& ts = boost::unit_test::framework::master_test_suite();
  for (int i = 1; i + 1 < ts.argc; ++i) {
    if (ts.argv[i] == "--" + name) return ts.argv[i + 1];
  }
  return def;
}

/// true (and a "HPSACTS_SKIP" line, which CTest turns into "skipped") if `path` is empty or missing.
inline bool skipIfMissing(const std::string& path, const std::string& what) {
  if (!path.empty() && std::filesystem::exists(path)) return false;
  std::cout << "HPSACTS_SKIP: " << what << " not found (" << (path.empty() ? "<no path given>" : path) << ")"
            << std::endl;
  return true;
}

/// One JSON object per line.
inline std::vector<nlohmann::json> readJsonl(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::vector<nlohmann::json> out;
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty()) out.push_back(nlohmann::json::parse(line));
  }
  return out;
}

/// The hps-java det -> tracking rotation, written out here on purpose (independent of the library):
/// x_trk = z_det, y_trk = x_det, z_trk = y_det.
inline Acts::RotationMatrix3 detToTrk() {
  Acts::RotationMatrix3 r;
  r << 0, 0, 1,  //
      1, 0, 0,   //
      0, 1, 0;
  return r;
}

/// Uniformly random proper rotation.
inline Acts::RotationMatrix3 randomRotation(std::mt19937_64& rng) {
  std::normal_distribution<double> g;
  Eigen::Quaterniond q(g(rng), g(rng), g(rng), g(rng));
  q.normalize();
  return q.toRotationMatrix();
}

inline Acts::Vector3 vec3(const nlohmann::json& j) { return {j.at(0).get<double>(), j.at(1).get<double>(), j.at(2).get<double>()}; }

}  // namespace hpsacts::test
