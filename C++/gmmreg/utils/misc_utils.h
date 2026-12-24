#ifndef GMMREG_UTILS_MISC_UTILS_H_
#define GMMREG_UTILS_MISC_UTILS_H_

#include <vector>

namespace gmmreg {
namespace utils {

// Convert a C string to upper or lower case in place; return it.
char* ToUpperInPlace(char* string);
char* ToLowerInPlace(char* string);

void ParseTokens(char* str, const char delims[],
                  std::vector<float>& tokens);
void ParseTokens(char* str, const char delims[],
                  std::vector<int>& tokens);

int GetConfigFullPath(const char* input_config,char* config_file);

}  // namespace utils
}  // namespace gmmreg

#endif  // GMMREG_UTILS_MISC_UTILS_H_
