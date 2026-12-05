#ifndef PARALLAL_H
#define PARALLAL_H

#ifdef PARALLEL
#include <tbb/task_arena.h>
#include <tbb/parallel_for_each.h>

using numrange = tbb::blocked_range<numb> ;

#define TASK_ARENA(n,code) \
    if (n) { tbb::task_arena arena(n); arena.execute([&]{code;}); } \
    else code ;

#define FOR_EACH \
    tbb::parallel_for_each

#define PARALLEL_FOR(first,last,grain,func) \
    tbb::parallel_for (numrange (first,last,grain), \
	[&](const numrange& chunk) \
	{ for (numb i (chunk.begin()) ; i != chunk.end() ; ++i) func(i) ; })

#else
#include <execution>

#define TASK_ARENA(n,code)	code
#define FOR_EACH		std::for_each

#define PARALLEL_FOR(first,last,grain,func) \
    { for (numb i (first) ; i != last ; ++i) func(i) ; }
#endif

#endif
