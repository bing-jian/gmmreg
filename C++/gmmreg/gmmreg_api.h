#ifndef GMMREG_GMMREG_API_H_
#define GMMREG_GMMREG_API_H_

#ifdef __cplusplus
extern "C"
#endif
    int
    gmmreg_api(const char* config_file, const char* method);

#ifdef __cplusplus
extern "C"
#endif
    void
    print_usage();

#endif  // GMMREG_GMMREG_API_H_
