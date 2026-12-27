/* The part of POSIX <regex.h> that htslib uses, on top of std::regex. */
#ifndef EUKGENE_REGEX_H
#define EUKGENE_REGEX_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct { void *impl; size_t re_nsub; } regex_t;
typedef ptrdiff_t regoff_t;
typedef struct { regoff_t rm_so, rm_eo; } regmatch_t;
#define REG_EXTENDED 1
#define REG_ICASE 2
#define REG_NOSUB 4
#define REG_NEWLINE 8
#define REG_NOMATCH 1
#define REG_BADPAT 2
int regcomp(regex_t *re, const char *pattern, int flags);
int regexec(const regex_t *re, const char *s, size_t n, regmatch_t m[], int flags);
size_t regerror(int code, const regex_t *re, char *buf, size_t size);
void regfree(regex_t *re);
#ifdef __cplusplus
}
#endif
#endif
