/* shim/cctk.h
 *
 * Minimal stand-in for the Cactus flesh header, so that the HydroDiskIDX
 * solution headers (diskid.hxx, torus_impl.hxx, bfield_impl.hxx) can be
 * compiled outside a Cactus configuration.
 *
 * This deliberately provides only the nine symbols those headers actually use
 * (checked with: grep -oh "CCTK_[A-Za-z_]*" ../src/diskid.hxx
 * ../src/torus_impl.hxx ../src/bfield_impl.hxx | sort -u). If a future edit to
 * the shared headers pulls in another CCTK facility, the standalone build will
 * fail loudly here rather than silently diverge from the thorn.
 *
 * It is found ahead of the real <cctk.h> because the standalone build passes
 * -Ishim; nothing under ../src/ is modified.
 */

#ifndef HYDRODISK_STANDALONE_CCTK_H
#define HYDRODISK_STANDALONE_CCTK_H

#include <cstdio>
#include <cstdlib>

typedef double CCTK_REAL;
typedef int CCTK_INT;

/* No GPU offloading and no forced inlining in the standalone build: the
   compiler is free to decide. */
#define CCTK_DEVICE
#define CCTK_HOST
#define CCTK_ATTRIBUTE_ALWAYS_INLINE

#define CCTK_WARN_ALERT 1

#define CCTK_VINFO(...)                                                        \
  do {                                                                         \
    std::fprintf(stderr, "INFO: ");                                            \
    std::fprintf(stderr, __VA_ARGS__);                                         \
    std::fprintf(stderr, "\n");                                                \
  } while (0)

#define CCTK_VWARN(level, ...)                                                 \
  do {                                                                         \
    (void)(level);                                                             \
    std::fprintf(stderr, "WARNING: ");                                         \
    std::fprintf(stderr, __VA_ARGS__);                                         \
    std::fprintf(stderr, "\n");                                                \
  } while (0)

#define CCTK_ERROR(msg)                                                        \
  do {                                                                         \
    std::fprintf(stderr, "ERROR: %s\n", (msg));                                \
    std::exit(EXIT_FAILURE);                                                   \
  } while (0)

#define CCTK_VERROR(...)                                                       \
  do {                                                                         \
    std::fprintf(stderr, "ERROR: ");                                           \
    std::fprintf(stderr, __VA_ARGS__);                                         \
    std::fprintf(stderr, "\n");                                                \
    std::exit(EXIT_FAILURE);                                                   \
  } while (0)

#endif /* HYDRODISK_STANDALONE_CCTK_H */
