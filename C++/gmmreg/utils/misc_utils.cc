#include "gmmreg/utils/misc_utils.h"

#include <cctype>
#include <cstdlib>

namespace gmmreg {
namespace utils {

namespace {

// Calls `add` with each non-empty token of `str`, as strtok() splits it.
template <typename Add>
void ForEachToken(const std::string& str, const char* delims, Add add) {
  std::string::size_type start = str.find_first_not_of(delims);
  while (start != std::string::npos) {
    const std::string::size_type end = str.find_first_of(delims, start);
    add(str.substr(start, end - start));
    start = str.find_first_not_of(delims, end);
  }
}

}  // namespace

std::string ToLower(std::string s) {
  for (char& c : s) c = std::tolower(static_cast<unsigned char>(c));
  return s;
}

void ParseTokens(const std::string& str, const char* delims,
                 std::vector<float>* tokens) {
  ForEachToken(str, delims, [tokens](const std::string& token) {
    tokens->push_back(std::atof(token.c_str()));
  });
}

void ParseTokens(const std::string& str, const char* delims,
                 std::vector<int>* tokens) {
  ForEachToken(str, delims, [tokens](const std::string& token) {
    tokens->push_back(std::atoi(token.c_str()));
  });
}

}  // namespace utils
}  // namespace gmmreg
