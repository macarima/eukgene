/*
 * Linked into every native Windows tool.
 *
 * The tools read and write bytes: BAM on a pipe, and text whose offsets are
 * later used for seeking (.fai). The Windows C runtime opens files and the
 * standard streams in text mode, which rewrites \n and stops at 0x1A. This runs
 * before main() and turns that off, so no tool source has to change for it.
 *
 * Non-ASCII paths are handled by utf8.manifest, not here.
 */
#include <windows.h>
#include <fcntl.h>
#include <io.h>
#include <stdio.h>
#include <stdlib.h>

static void __attribute__((constructor)) eukgene_win_init(void)
{
	_fmode = _O_BINARY;
	_setmode(0, _O_BINARY);
	_setmode(1, _O_BINARY);
	_setmode(2, _O_BINARY);
	/* A crash must reach Snakemake as an exit code, not wait behind a dialog. */
	SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX);
}
