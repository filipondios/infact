#pragma once
// Helpers shared by the test files.
#include <catch2/catch_test_macros.hpp>

#include <gmpxx.h>

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace support {

/// Rows of a fixture TSV (comment lines starting with '#' skipped).
inline std::vector<std::vector<std::string>> read_tsv(const std::string& name) {
  std::ifstream in(std::string(LENSTRA_FIXTURES_DIR) + "/" + name);
  REQUIRE(in.good());
  std::vector<std::vector<std::string>> rows;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::vector<std::string> cells;
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, '\t')) cells.push_back(cell);
    rows.push_back(std::move(cells));
  }
  return rows;
}

/// "p^e,q^f" -> {(p,e),(q,f)}
inline std::vector<std::pair<mpz_class, unsigned>> parse_factors(const std::string& text) {
  std::vector<std::pair<mpz_class, unsigned>> out;
  std::stringstream ss(text);
  std::string term;
  while (std::getline(ss, term, ',')) {
    const auto caret = term.find('^');
    out.emplace_back(mpz_class(term.substr(0, caret)),
                     static_cast<unsigned>(std::stoul(term.substr(caret + 1))));
  }
  return out;
}

}  // namespace support
