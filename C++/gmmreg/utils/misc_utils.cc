#include "gmmreg/utils/misc_utils.h"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>

namespace gmmreg {
namespace utils {

char *ToUpperInPlace(char *string) {
  char *s;
  if (string) {
    for (s = string;  *s;  ++s) {
      *s = toupper(*s);
    }
  }
  return string;
}

char *ToLowerInPlace(char *string) {
  char *s;
  if (string) {
    for (s = string;  *s;  ++s) {
      *s = tolower(*s);
    }
  }
  return string;
}


void ParseTokens(char* str, const char delims[],
    std::vector<float>& tokens) {
  char* pch = strtok (str, delims);
  while (pch != NULL) {
    tokens.push_back(atof(pch));
    pch = strtok (NULL, delims);
  }
}

void ParseTokens(char* str, const char delims[],
    std::vector<int>& tokens) {
  char* pch = strtok (str, delims);
  while (pch != NULL) {
    tokens.push_back(atoi(pch));
    pch = strtok (NULL, delims);
  }
}

int GetConfigFullPath(const char* input_config, char* config_file) {
#ifdef WIN32
  const int BUFSIZE = 1024;
  char* lpPart[BUFSIZE] = {NULL};
  int retval = GetFullPathName(input_config,
      BUFSIZE, config_file, lpPart);

  if (retval == 0) {
    // Handle an error condition.
    printf ("GetFullPathName failed (%d)\n", GetLastError());
    return -1;
  }
#else
  strcpy(config_file, input_config);
#endif
  return 0;
}

}  // namespace utils
}  // namespace gmmreg
