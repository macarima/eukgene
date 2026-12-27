/* From Assembly Studio (macarima), relicensed for this project by its author. */
#include <windows.h>
#include <io.h>
#include <errno.h>
#include "fastp_port.h"

ssize_t fp_pwrite(int fd, const void *buf, size_t n, long long offset)
{
	OVERLAPPED o = {};
	DWORD done = 0;
	o.Offset = (DWORD) offset;
	o.OffsetHigh = (DWORD) (offset >> 32);
	if (n > 1u << 30) n = 1u << 30;
	if (WriteFile((HANDLE) _get_osfhandle(fd), buf, (DWORD) n, &done, &o)) return done;
	errno = GetLastError() == ERROR_DISK_FULL ? ENOSPC : EIO;
	return -1;
}

int fp_truncate(int fd, long long size) { return _chsize_s(fd, size) ? -1 : 0; }

void fp_short_wait(void)
{
	static thread_local HANDLE timer = NULL;
	static thread_local int spins = 0;
	if (++spins % 64) { SwitchToThread(); return; }
	if (!timer) timer = CreateWaitableTimerExW(NULL, NULL, 2 /* high resolution */, TIMER_ALL_ACCESS);
	LARGE_INTEGER due;
	due.QuadPart = -1000; /* 0.1 ms */
	if (timer && SetWaitableTimer(timer, &due, 0, NULL, NULL, FALSE)) WaitForSingleObject(timer, 50);
	else Sleep(1);
}
