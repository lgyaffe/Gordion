#ifndef OS_H
#define OS_H

#if defined(__APPLE__) || defined(__MACH__)
#include <sys/sysctl.h>
#define PAGESIZE 16 * 1024
inline int numcores()			// return # of (available) cores
    {
    int    cnt (0) ;
    size_t len { sizeof (cnt) } ;
    return sysctlbyname ("hw.logicalcpu", &cnt, &len, NULL, 0) ? 0 : cnt ;
    }
inline size_t memtot()			// return total system memory
    {
    uint64_t mem (0) ;
    size_t   len { sizeof(mem) } ;
    return sysctlbyname ("hw.memsize", &mem, &len, NULL, 0) ? 0 : mem ;
    }
inline size_t memused()			// return total memory used
    {
    struct rusage usage ;
    getrusage (RUSAGE_SELF, &usage) ;
    return usage.ru_maxrss ;
    }
inline double usermsec()		// return user mode cpu msec
    {
    struct rusage usage ;
    getrusage (RUSAGE_SELF, &usage) ;
    return usage.ru_utime.tv_sec * 1000 + usage.ru_utime.tv_usec * 1.e-3 ;
    }
inline double sysmsec()			// return kernel mode cpu msec
    {
    struct rusage usage ;
    getrusage (RUSAGE_SELF, &usage) ;
    return usage.ru_stime.tv_sec * 1000 + usage.ru_stime.tv_usec * 1.e-3 ;
    }

#elif defined (__linux__)
#include <unistd.h>
#include <sys/resource.h>
#include <thread>
#define PAGESIZE 4096
inline uint numcores()
    {
    uint count { std::thread::hardware_concurrency() } ;
    return count ? count : 1 ;
    }
inline size_t memtot()
    {
    long pages	   { sysconf (_SC_PHYS_PAGES) } ;
    long page_size { sysconf (_SC_PAGE_SIZE) } ;
    return pages * page_size ;
    }
inline size_t memused()
    {
    struct rusage usage ;
    getrusage (RUSAGE_SELF, &usage) ;
    return usage.ru_maxrss * 1024 ;
    }
inline double usermsec()
    {
    struct rusage usage ;
    getrusage (RUSAGE_SELF, &usage) ;
    return usage.ru_stime.tv_sec + usage.ru_stime.tv_usec * 1.e-3 ;
    }
inline double sysmsec()
    {
    struct rusage usage ;
    getrusage (RUSAGE_SELF, &usage) ;
    return usage.ru_utime.tv_sec + usage.ru_utime.tv_usec * 1.e-3 ;
    }

#elif defined(_WIN32) || defined(_WIN64)
#include <windows.h>
#include <psapi.h>
#define PAGESIZE 4096
inline int numcores()
    {
    int count { GetActiveProcessorCount (ALL_PROCESSOR_GROUPS) } ;
    return count ? count : 1 ;
    }
inline size_t memtot()
    {
    ULONGLONG mem_siz { 0 } ;
    if (GetPhysicallyInstalledSystemMemory (&mem_kb)) mem_siz *= 1024 ;
    return mem_siz ;
    }
inline size_t memused()
    {
    PROCESS_MEMORY_COUNTERS pmc ;
    GetProcessMemoryInfo (GetCurrentProcess(), &pmc, sizeof(pmc)) ;
    return pmc.PeakWorkingSetSize ;
    }
inline double usermsec()
    {
    HANDLE	hproc { GetCurrentProcess() } ;
    FILETIME	creat, exit, kern, user ;
    GetProcessTimes (hproc, &creat, &exit, &kern, &user) ;
    ULONGLONG uli ;
    uli.LowPart  = user.dwLowDateTime  ;
    uli.HighPart = user.dwHighDateTime ;
    return static_cast<double>(uli) * 1.e-4 ;
    }
inline double sysmsec()
    {
    HANDLE	hproc { GetCurrentProcess() } ;
    FILETIME	creat, exit, kern, user ;
    GetProcessTimes (hproc, &creat, &exit, &kern, &user) ;
    ULONGLONG uli ;
    uli.LowPart  = kern.dwLowDateTime  ;
    uli.HighPart = kern.dwHighDateTime ;
    return static_cast<double>(uli) * 1.e-4 ;
    }

#endif

#endif
