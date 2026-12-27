/* What fastp's parallel writer needs on Windows. From Assembly Studio
   (macarima), relicensed for this project by its author. */
#ifndef FASTP_PORT_H
#define FASTP_PORT_H
#include <sys/types.h>
#include <unistd.h>
/* Writes at a position, which several threads do at once in one file. */
ssize_t fp_pwrite(int fd, const void *buf, size_t n, long long offset);
int fp_truncate(int fd, long long size);
/* A wait of microseconds. Windows rounds short sleeps up to 1 to 15 ms, which
   would slow down every batch of reads. */
void fp_short_wait(void);
#define pwrite fp_pwrite
#define ftruncate fp_truncate
#endif
