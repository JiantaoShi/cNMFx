/* A small pthread pool. Workers never call the R API; the main thread prints
   progress and watches for user interrupts. */
#include <pthread.h>
#include <stdlib.h>
#include <time.h>
#include <sys/time.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "cnmfx.h"

typedef struct {
    pthread_mutex_t lock;
    pthread_cond_t wake;
    int njobs, next, done, live;
    volatile int cancel;
    job_fn fn;
    void *ctx;
} pool_t;

static void *worker(void *arg) {
    pool_t *p = (pool_t *)arg;
    pthread_mutex_lock(&p->lock);
    while (!p->cancel && p->next < p->njobs) {
        int j = p->next++;
        pthread_mutex_unlock(&p->lock);
        p->fn(p->ctx, j, &p->cancel);
        pthread_mutex_lock(&p->lock);
        p->done++;
        pthread_cond_signal(&p->wake);
    }
    p->live--;
    pthread_cond_signal(&p->wake);
    pthread_mutex_unlock(&p->lock);
    return NULL;
}

static void check_interrupt(void *unused) { (void)unused; R_CheckUserInterrupt(); }

static double now(void) {
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return tv.tv_sec + 1e-6 * tv.tv_usec;
}

static void progress(const char *label, int done, int njobs, int nthreads, double t) {
    Rprintf("  %s: %d/%d done, %.0f s elapsed", label, done, njobs, t);
    /* The first round finishes together, so a rate means nothing before it has */
    if (done < njobs && done >= nthreads) Rprintf(", about %.0f s left", t / done * (njobs - done));
    Rprintf("\n");
    R_FlushConsole();
}

int pool_run(int njobs, int nthreads, job_fn fn, void *ctx, int verbose, const char *label) {
    if (njobs <= 0) return 0;
    if (nthreads > njobs) nthreads = njobs;
    if (nthreads < 1) nthreads = 1;

    pool_t p = {.njobs = njobs, .fn = fn, .ctx = ctx};
    pthread_mutex_init(&p.lock, NULL);
    pthread_cond_init(&p.wake, NULL);
    pthread_t *th = (pthread_t *)malloc(sizeof(pthread_t) * (size_t)nthreads);
    int started = 0;
    if (th) {
        pthread_mutex_lock(&p.lock);
        for (; started < nthreads; started++) {
            if (pthread_create(&th[started], NULL, worker, &p)) break;
            p.live++;
        }
        pthread_mutex_unlock(&p.lock);
    }
    if (!started) { /* no threads available: run in the main thread */
        for (int j = 0; j < njobs; j++) fn(ctx, j, &p.cancel);
    } else {
        const double t0 = now();
        double shown = t0, checked = t0;
        pthread_mutex_lock(&p.lock);
        while (p.live > 0) {
            struct timeval tv;
            struct timespec ts;
            gettimeofday(&tv, NULL);
            tv.tv_usec += 200000;
            ts.tv_sec = tv.tv_sec + tv.tv_usec / 1000000;
            ts.tv_nsec = (long)(tv.tv_usec % 1000000) * 1000L;
            pthread_cond_timedwait(&p.wake, &p.lock, &ts);
            const double t = now();
            if (t - checked < 0.2) continue;
            checked = t;
            const int done = p.done;
            pthread_mutex_unlock(&p.lock);
            const int stop = !R_ToplevelExec(check_interrupt, NULL);
            /* At most one progress line every 30 s */
            if (verbose && !stop && done > 0 && done < njobs && t - shown >= 30.0) {
                progress(label, done, njobs, nthreads, t - t0);
                shown = t;
            }
            pthread_mutex_lock(&p.lock);
            if (stop) p.cancel = 1;
        }
        pthread_mutex_unlock(&p.lock);
        for (int i = 0; i < started; i++) pthread_join(th[i], NULL);
        if (verbose && !p.cancel) progress(label, p.done, njobs, nthreads, now() - t0);
    }
    free(th);
    pthread_cond_destroy(&p.wake);
    pthread_mutex_destroy(&p.lock);
    return p.cancel;
}

void *al_malloc(size_t bytes) {
    char *raw = (char *)malloc(bytes + 64 + sizeof(void *));
    if (!raw) return NULL;
    uintptr_t a = ((uintptr_t)raw + sizeof(void *) + 63) & ~(uintptr_t)63;
    ((void **)a)[-1] = raw;
    return (void *)a;
}

void al_free(void *p) { if (p) free(((void **)p)[-1]); }
