#include "lenstra/format.hpp"
#include <iomanip>
#include <map>
#include <sstream>
#include <string>

namespace lenstra {
namespace {

std::string json_quote(const std::string &s) {
  std::string out = "\"";
  for (const char ch : s) {
    const auto c = static_cast<unsigned char>(ch);
    switch (c) {
    case '"':
      out += "\\\"";
      break;
    case '\\':
      out += "\\\\";
      break;
    case '\n':
      out += "\\n";
      break;
    case '\r':
      out += "\\r";
      break;
    case '\t':
      out += "\\t";
      break;
    default:
      if (c < 0x20) {
        std::ostringstream esc;
        esc << "\\u" << std::hex << std::setw(4) << std::setfill('0')
            << static_cast<int>(c);
        out += esc.str();
      } else {
        out += static_cast<char>(c);
      }
    }
  }
  out += '"';
  return out;
}

bool is_prime_result(const Factors &factors) {
  return factors.size() == 1 && factors.begin()->second == 1;
}

bool has_partial(const mpz_class &n, const Result &result) {
  if (!result.primes.empty())
    return true;
  return !(result.unfactored.size() == 1 && result.unfactored.front() == n);
}

} // namespace

std::string format_number(const mpz_class &n, Base base) {
  switch (base) {
  case Base::Bin:
    return "0b" + n.get_str(2);
  case Base::Oct:
    return "0o" + n.get_str(8);
  case Base::Hex:
    return "0x" + n.get_str(16);
  case Base::Dec:
    return n.get_str(10);
  }
  return n.get_str(10);
}

std::string format_result(const mpz_class &n, const Factors &factors,
                          Base base) {
  if (is_prime_result(factors))
    return format_number(n, base) + " is prime (Miller-Rabin).";

  std::string out = format_number(n, base) + " = ";
  bool first = true;

  for (const auto &[p, e] : factors) {
    if (!first)
      out += " * ";
    first = false;
    out += format_number(p, base);
    if (e > 1)
      out += "^" + std::to_string(e);
  }
  return out + "  (composite, verified with Miller-Rabin)";
}

std::string format_failure(const mpz_class &n, const Result &result,
                           const Options &options, Base base) {
  const unsigned long b1 = result.last_ecm ? result.last_ecm->b1 : options.b1;
  const unsigned curves =
      result.last_ecm ? result.last_ecm->curves : options.curves;
  const std::string suggestion = " with b1=" + std::to_string(b1) + " and " +
                                 std::to_string(curves) +
                                 " curves. Try larger values.";
  if (!has_partial(n, result))
    return "Could not factorize " + format_number(n, base) + suggestion;

  std::string out = format_number(n, base) + " = ";
  bool first = true;

  for (const auto &[p, e] : result.primes) {
    if (!first)
      out += " * ";
    first = false;
    out += format_number(p, base);
    if (e > 1)
      out += "^" + std::to_string(e);
  }

  for (const auto &composite : result.unfactored) {
    if (!first)
      out += " * ";
    first = false;
    out += "[C" + std::to_string(composite.get_str().size()) + "]";
  }

  // Distinct cofactors, with their multiplicity when repeated.
  std::map<mpz_class, unsigned> distinct;
  for (const auto &composite : result.unfactored)
    ++distinct[composite];

  std::string list;
  for (const auto &[composite, count] : distinct) {
    if (!list.empty())
      list += ", ";
    list += format_number(composite, base);
    if (count > 1)
      list += "^" + std::to_string(count);
  }

  const char *label = distinct.size() == 1 && distinct.begin()->second == 1
                          ? "unfactored composite "
                          : "unfactored composites ";
  return out + "  (incomplete: " + label + list + ")" + suggestion;
}

std::string json_success(const mpz_class &n, const Result &result,
                         const Options &options) {
  const Factors &factors = result.primes;
  std::ostringstream out;
  out << "{\"number\": " << n.get_str()
      << ", \"prime\": " << (is_prime_result(factors) ? "true" : "false")
      << ", \"factors\": {";
  bool first = true;

  for (const auto &[p, e] : factors) {
    if (!first)
      out << ", ";
    first = false;
    out << json_quote(p.get_str()) << ": " << e;
  }

  out << "}";

  if (!options.auto_params) {
    out << ", \"b1\": " << options.b1 << ", \"curves\": " << options.curves;
  } else {
    // Only primes that ECM actually produced carry bounds.
    std::string bounds;
    for (const auto &[p, origin] : result.origins) {
      if (origin.method != Method::Ecm)
        continue;

      if (!bounds.empty())
        bounds += ", ";
      bounds += json_quote(p.get_str()) + ": [" + std::to_string(origin.b1) +
                ", " + std::to_string(origin.b2) + "]";
    }
    if (!bounds.empty())
      out << ", \"factor_bounds\": {" << bounds << "}";
  }
  out << "}";
  return out.str();
}

std::string json_failure(const mpz_class &n, const std::string &error,
                         const Result &result) {
  std::string out = "{\"number\": " + n.get_str() +
                    ", \"factored\": false, \"error\": " + json_quote(error);

  if (has_partial(n, result)) {
    out += ", \"factors\": {";
    bool first = true;

    for (const auto &[p, e] : result.primes) {
      if (!first)
        out += ", ";
      first = false;
      out += json_quote(p.get_str()) + ": " + std::to_string(e);
    }

    out += "}, \"unfactored\": [";
    first = true;

    for (const auto &composite : result.unfactored) {
      if (!first)
        out += ", ";
      first = false;
      out += json_quote(composite.get_str());
    }
    out += "]";
  }
  return out + "}";
}

} // namespace lenstra
