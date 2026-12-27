/*
 * A stable qsort(), replacing the C runtime's.
 *
 * glibc's qsort is a merge sort and keeps equal elements in order; the one in
 * msvcrt does not. StringTie and gffcompare sort records with ties, so with the
 * stock function their output differs between Linux and Windows.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>

typedef int (*cmp_t)(const void *, const void *);

static void sort(char *a, char *tmp, size_t n, size_t size, cmp_t cmp)
{
	if (n < 2) return;
	size_t h = n / 2;
	char *l = a, *le = a + h * size, *r = le, *re = a + n * size, *d = tmp;
	sort(a, tmp, h, size, cmp);
	sort(le, tmp, n - h, size, cmp);
	if (cmp(le - size, le) <= 0) return;
	while (l < le && r < re) {
		if (cmp(l, r) <= 0) { memcpy(d, l, size); l += size; }
		else { memcpy(d, r, size); r += size; }
		d += size;
	}
	/* What is left of the right half is already in place. */
	memcpy(d, l, le - l);
	d += le - l;
	memcpy(a, tmp, d - tmp);
}

void qsort(void *base, size_t n, size_t size, cmp_t cmp)
{
	int e = errno;
	if (n < 2 || size == 0) return;
	char *tmp = malloc(n * size);
	if (!tmp) abort(); /* sorting unstably instead would change results silently */
	sort(base, tmp, n, size, cmp);
	free(tmp);
	errno = e;
}
