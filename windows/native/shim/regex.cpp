#include "regex.h"
#include <cstdio>
#include <regex>

extern "C" int regcomp(regex_t *re, const char *pattern, int flags)
{
	auto f = (flags & REG_EXTENDED) ? std::regex::extended : std::regex::basic;
	if (flags & REG_ICASE) f |= std::regex::icase;
	re->impl = nullptr;
	try {
		auto *r = new std::regex(pattern, f);
		re->impl = r;
		re->re_nsub = r->mark_count();
	} catch (...) { return REG_BADPAT; }
	return 0;
}

extern "C" int regexec(const regex_t *re, const char *s, size_t n, regmatch_t m[], int)
{
	std::cmatch c;
	try {
		if (!std::regex_search(s, c, *static_cast<const std::regex *>(re->impl))) return REG_NOMATCH;
	} catch (...) { return REG_NOMATCH; }
	for (size_t i = 0; i < n; ++i) {
		bool ok = i < c.size() && c[i].matched;
		m[i].rm_so = ok ? c.position(i) : -1;
		m[i].rm_eo = ok ? c.position(i) + c.length(i) : -1;
	}
	return 0;
}

extern "C" size_t regerror(int code, const regex_t *, char *buf, size_t size)
{
	return 1 + snprintf(buf, size, "%s", code == REG_NOMATCH ? "no match" : "invalid regular expression");
}

extern "C" void regfree(regex_t *re) { delete static_cast<std::regex *>(re->impl); re->impl = nullptr; }
