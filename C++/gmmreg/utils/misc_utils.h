#ifndef GMMREG_UTILS_MISC_UTILS_H_
#define GMMREG_UTILS_MISC_UTILS_H_

#include <string>
#include <vector>

namespace gmmreg {

// The separators of the numbers in a list value such as "sigma = .3 .2 .1":
// spaces, tabs, commas and semicolons. ('-' used to be one too, which broke
// negative numbers and exponents like 1e-3.)
inline constexpr char kListDelimiters[] = " \t,;";

// Returns `s` in lower case (ASCII).
std::string ToLower(std::string s);

// Appends the numbers in `str` to `tokens`. Tokens are separated by any of
// the characters in `delims`; empty tokens are skipped, and each token is
// read as by atof() / atoi() (0 if it does not start with a number).
void ParseTokens(const std::string& str, const char* delims, std::vector<float>* tokens);
void ParseTokens(const std::string& str, const char* delims, std::vector<int>* tokens);

}  // namespace gmmreg

#endif  // GMMREG_UTILS_MISC_UTILS_H_
