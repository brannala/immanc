/*
 * immanc -- testing for immigrant ancestry from multilocus genotypes
 *
 * Method: Rannala, B. and Mountain, J.L. (1997) Detecting immigration by
 * using multilocus genotypes. Proc. Natl. Acad. Sci. USA 94:9197-9201.
 *
 * Release 5.0 (October 1998): B. Rannala and J.L. Mountain; lexicon code
 * borrowed from "dnastat.c" by Eric Minch (Stanford).
 *
 * Release 5.1 (2026): modernized C99 port of release 5.0. The statistical
 * calculations, the order of random-number draws and the output layout are
 * unchanged, so a run with the same data and seed reproduces release 5.0,
 * except where a bug was fixed:
 *   - Windows (CRLF) line endings: the trailing '\r' made every second
 *     allele a distinct allele, giving wrong allele counts and results.
 *   - critical value for the power tests: release 5.0 used
 *     iterations/(int)(1/alpha) - 1, which truncates 1/0.05 to 19 on x87
 *     hardware (5.2% test) and is wrong for any alpha whose reciprocal is
 *     not an integer (alpha = 0.3 gave a 0.333 test). Now floor(n*alpha)-1.
 *   - names are no longer truncated in the output (%10.8s etc.).
 *   - malformed lines, duplicate individual/marker lines and individuals
 *     listed in two populations are reported as errors instead of crashing
 *     or being silently overwritten; no line-length limit; stdin input works.
 *   - gets() buffer overflows removed; exits normally (status 0) instead of
 *     waiting for "quit" and exiting with status 8.
 *
 * Build: cc -std=c99 -O2 -o immanc immanc.c -lm
 */

#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>          /* getopt */
#ifdef _WIN32
#include <io.h>              /* _isatty */
#endif

#define VERSION        "5.1"
#define MINITERATIONS  100
#define MAXITERATIONS  1000000L
#define MAXGEN         5          /* generations 0 .. MAXGEN-1 */
#define DEFAULTALPHA   0.05
#define DEFAULTSEED    23
#define CLI_ITERATIONS 10000

/* ------------------------------------------------------------------------- */
/* errors and memory                                                           */

static const char *progname = "immanc";

static void die(const char *fmt, ...)
{
	va_list ap;
	fprintf(stderr, "%s: ", progname);
	va_start(ap, fmt);
	vfprintf(stderr, fmt, ap);
	va_end(ap);
	fputc('\n', stderr);
	exit(EXIT_FAILURE);
}

static void *xmalloc(size_t n)
{
	void *p = malloc(n ? n : 1);
	if (!p) die("out of memory");
	return p;
}

/* read a line of any length (portable replacement for POSIX getline);
   returns its length, or -1 at end of file */
static long read_line(char **buf, size_t *cap, FILE *f)
{
	size_t n = 0;
	int c;

	if (!*buf || *cap < 2) {
		*cap = 256;
		*buf = realloc(*buf, *cap);
		if (!*buf) die("out of memory");
	}
	while ((c = getc(f)) != EOF) {
		if (n + 2 > *cap) {
			*cap *= 2;
			*buf = realloc(*buf, *cap);
			if (!*buf) die("out of memory");
		}
		(*buf)[n++] = (char)c;
		if (c == '\n') break;
	}
	(*buf)[n] = '\0';
	return (n == 0 && c == EOF) ? -1 : (long)n;
}

static void *xcalloc(size_t n, size_t size)
{
	void *p = calloc(n ? n : 1, size ? size : 1);
	if (!p) die("out of memory");
	return p;
}

static void *xrealloc(void *q, size_t n)
{
	void *p = realloc(q, n ? n : 1);
	if (!p) die("out of memory");
	return p;
}

static char *xstrdup(const char *s)
{
	size_t n = strlen(s) + 1;
	return memcpy(xmalloc(n), s, n);
}

/* ------------------------------------------------------------------------- */
/* Name table: strings numbered 0,1,2,... in order of first appearance        */
/* (replaces the lexicon binary tree of release 5.0, same numbering)          */

typedef struct {
	char **name;     /* name[i] for index i */
	int n, cap;
	int *slot;       /* open-addressing hash table of indices, -1 = empty */
	int nslot;
} Names;

static unsigned long hash_str(const char *s)
{
	unsigned long h = 5381;
	while (*s) h = h * 33 + (unsigned char)*s++;
	return h;
}

static void names_init(Names *t)
{
	t->n = 0;
	t->cap = 16;
	t->name = xmalloc(t->cap * sizeof(char *));
	t->nslot = 64;
	t->slot = xmalloc(t->nslot * sizeof(int));
	for (int i = 0; i < t->nslot; i++) t->slot[i] = -1;
}

static int names_find(const Names *t, const char *s)
{
	unsigned long h = hash_str(s) & (t->nslot - 1);
	while (t->slot[h] >= 0) {
		if (strcmp(t->name[t->slot[h]], s) == 0) return t->slot[h];
		h = (h + 1) & (t->nslot - 1);
	}
	return -1;
}

static void names_rehash(Names *t)
{
	free(t->slot);
	t->nslot *= 2;
	t->slot = xmalloc(t->nslot * sizeof(int));
	for (int i = 0; i < t->nslot; i++) t->slot[i] = -1;
	for (int i = 0; i < t->n; i++) {
		unsigned long h = hash_str(t->name[i]) & (t->nslot - 1);
		while (t->slot[h] >= 0) h = (h + 1) & (t->nslot - 1);
		t->slot[h] = i;
	}
}

/* index of s, adding it if absent */
static int names_get(Names *t, const char *s)
{
	int i = names_find(t, s);
	if (i >= 0) return i;
	if (t->n == t->cap) {
		t->cap *= 2;
		t->name = xrealloc(t->name, t->cap * sizeof(char *));
	}
	t->name[t->n] = xstrdup(s);
	if (2 * (t->n + 1) > t->nslot) {
		t->n++;
		names_rehash(t);
	} else {
		unsigned long h = hash_str(s) & (t->nslot - 1);
		while (t->slot[h] >= 0) h = (h + 1) & (t->nslot - 1);
		t->slot[h] = t->n++;
	}
	return t->n - 1;
}

/* ------------------------------------------------------------------------- */
/* Random numbers: minimal standard generator of Park & Miller (1988) with a  */
/* Bays-Durham shuffle, as "ran1" in Numerical Recipes in C (2nd ed.), which  */
/* release 5.0 used. Kept bit-for-bit so results reproduce release 5.0.       */

#define IA 16807
#define IM 2147483647
#define AM (1.0 / IM)
#define IQ 127773
#define IR 2836
#define NTAB 32
#define NDIV (1 + (IM - 1) / NTAB)
#define EPS 1.2e-7
#define RNMX (1.0 - EPS)

static long idum = -DEFAULTSEED;

static float ran1(long *idum)
{
	int j;
	long k;
	static long iy = 0;
	static long iv[NTAB];
	float temp;

	if (*idum <= 0 || !iy) {
		if (-(*idum) < 1) *idum = 1;
		else *idum = -(*idum);
		for (j = NTAB + 7; j >= 0; j--) {
			k = (*idum) / IQ;
			*idum = IA * (*idum - k * IQ) - IR * k;
			if (*idum < 0) *idum += IM;
			if (j < NTAB) iv[j] = *idum;
		}
		iy = iv[0];
	}
	k = (*idum) / IQ;
	*idum = IA * (*idum - k * IQ) - IR * k;
	if (*idum < 0) *idum += IM;
	j = (int)(iy / NDIV);
	iy = iv[j];
	iv[j] = *idum;
	if ((temp = (float)(AM * iy)) > RNMX) return (float)RNMX;
	return temp;
}

/* ------------------------------------------------------------------------- */
/* Genotype probabilities                                                      */

/* Probability of a genotype given the allele counts of a sample of npopinds
   diploid individuals: posterior predictive under a Dirichlet(1/k) prior. */
static double calcProb(const int geno[2], const int *absFreq, int npopinds, int nalleles)
{
	if (geno[0] == geno[1])
		return (absFreq[geno[0]] + 1. / nalleles + 1) * (absFreq[geno[0]] + 1. / nalleles)
		       / ((2. * npopinds + 2) * (2. * npopinds + 1));
	return 2. * (absFreq[geno[0]] + 1. / nalleles) * (absFreq[geno[1]] + 1. / nalleles)
	       / ((2. * npopinds + 2) * (2. * npopinds + 1));
}

/* Probability of a genotype with one allele from each of two samples (F1). */
static double calcProbMix(const int geno[2], const int *absFreqG, const int *absFreqGG,
                          int npopindsG, int npopindsGG, int nalleles)
{
	if (geno[0] == geno[1])
		return (absFreqG[geno[0]] + 1. / nalleles) * (absFreqGG[geno[0]] + 1. / nalleles)
		       / ((2. * npopindsG + 1) * (2. * npopindsGG + 1));
	return ((absFreqG[geno[0]] + 1. / nalleles) * (absFreqGG[geno[1]] + 1. / nalleles)
	        + (absFreqG[geno[1]] + 1. / nalleles) * (absFreqGG[geno[0]] + 1. / nalleles))
	       / (1. * (2. * npopindsG + 1) * (2. * npopindsGG + 1));
}

/* Probability under immigrant ancestry mixGen generations ago (mixGen >= 1):
   P_own + 0.5^(mixGen-1) * (P_F1 - P_own). */
static double mixProb(double probOwn, double probF1, int mixGen)
{
	return probOwn + pow(0.5, (mixGen - 1)) * (probF1 - probOwn);
}

/* Draw a random genotype from a sample's predictive distribution. */
static void getRandomGenotype(int genotype[2], const int *absFreq, int nalleles, int npopinds)
{
	int geno[2];
	double randomNum = ran1(&idum), cum1, cum2 = 0;

	for (int i = 0; i < nalleles; i++)
		for (int ii = i; ii < nalleles; ii++) {
			cum1 = cum2;
			geno[0] = i;
			geno[1] = ii;
			cum2 += calcProb(geno, absFreq, npopinds, nalleles);
			if (randomNum >= cum1 && randomNum < cum2) {
				genotype[0] = i;
				genotype[1] = ii;
				return;
			}
		}
	die("internal error: no genotype found (random number %.6f, cumulative %.6f)", randomNum, cum2);
}

/* Draw a random genotype under immigrant ancestry mixGen generations ago
   (mixGen = 0: from sample G). */
static void getRandomGenotypeMix(int genotype[2], const int *absFreqG, const int *absFreqGG,
                                 int nalleles, int mixGen, int npopindsG, int npopindsGG)
{
	int geno[2];
	double randomNum = ran1(&idum), cum1, cum2 = 0, probGeno, probGenoMix;

	for (int i = 0; i < nalleles; i++)
		for (int ii = i; ii < nalleles; ii++) {
			cum1 = cum2;
			geno[0] = i;
			geno[1] = ii;
			probGeno = calcProb(geno, absFreqG, npopindsG, nalleles);
			if (mixGen > 0) {
				probGenoMix = calcProbMix(geno, absFreqG, absFreqGG, npopindsG, npopindsGG, nalleles);
				cum2 += probGeno + pow(0.5, (mixGen - 1)) * (probGenoMix - probGeno);
			} else
				cum2 += probGeno;
			if (randomNum >= cum1 && randomNum < cum2) {
				genotype[0] = i;
				genotype[1] = ii;
				return;
			}
		}
	die("internal error: no genotype found (random number %.6f, cumulative %.6f)", randomNum, cum2);
}

/* x > y, treating values within a relative 1e-9 as equal. Log-likelihood
   ratios of different genotypes are often mathematically equal (discrete
   data); summed in a different order they differ in the last bits, and a
   strict comparison then counted such ties inconsistently (release 5.0). */
#ifdef IMMANC_RELEASE5
#define GT(x, y) ((x) > (y))
#else
#define GT(x, y) ((x) > (y) + 1e-9 * (1.0 + fabs(y)))
#endif

static int cmp_double(const void *a, const void *b)
{
	double x = *(const double *)a, y = *(const double *)b;
	return (x > y) - (x < y);
}

static void sort(long n, double *a)
{
	qsort(a, (size_t)n, sizeof(double), cmp_double);
}

/* ------------------------------------------------------------------------- */
/* Input                                                                       */

typedef struct {
	int ind, pop, mark, a1, a2;
} Record;

typedef struct {
	Names inds, pops, marks;
	Names *alleles;          /* alleles[m]: allele names of marker m */
	int nalleleTables;
	Record *rec;
	int nrec, caprec;
} Data;

static void read_data(FILE *in, const char *fname, Data *d)
{
	char *line = NULL;
	size_t cap = 0;
	long len;
	long lineno = 0;

	names_init(&d->inds);
	names_init(&d->pops);
	names_init(&d->marks);
	d->alleles = NULL;
	d->nalleleTables = 0;
	d->rec = NULL;
	d->nrec = d->caprec = 0;

	while ((len = read_line(&line, &cap, in)) != -1) {
		char *p = line, *tok[6];
		int ntok = 0;
		lineno++;
		if (lineno == 1 && (unsigned char)p[0] == 0xEF && (unsigned char)p[1] == 0xBB
		    && (unsigned char)p[2] == 0xBF)
			p += 3;                                  /* UTF-8 byte-order mark */
		while (*p && isspace((unsigned char)*p)) p++;
		if (*p == '\0' || *p == '%') continue;           /* blank or comment */
		for (char *t = strtok(p, " \t\r\n\v\f"); t; t = strtok(NULL, " \t\r\n\v\f")) {
			if (ntok == 6) break;
			tok[ntok++] = t;
		}
		if (ntok != 5)
			die("%s, line %ld: expected 5 fields (individual population marker allele1 allele2), found %s%d",
			    fname, lineno, ntok > 5 ? "more than " : "", ntok > 5 ? 5 : ntok);

		Record r;
		int known = names_find(&d->inds, tok[0]);
		r.ind = names_get(&d->inds, tok[0]);
		r.pop = names_get(&d->pops, tok[1]);
		r.mark = names_get(&d->marks, tok[2]);
		if (r.mark >= d->nalleleTables) {
			d->alleles = xrealloc(d->alleles, (r.mark + 1) * sizeof(Names));
			names_init(&d->alleles[r.mark]);
			d->nalleleTables = r.mark + 1;
		}
		r.a1 = names_get(&d->alleles[r.mark], tok[3]);
		r.a2 = names_get(&d->alleles[r.mark], tok[4]);

		if (known >= 0) {
			for (int k = 0; k < d->nrec; k++) {
				const Record *q = &d->rec[k];
				if (q->ind != r.ind) continue;
				if (q->pop != r.pop)
					die("%s, line %ld: individual %s is listed in two populations (%s and %s)",
					    fname, lineno, tok[0], d->pops.name[q->pop], tok[1]);
				if (q->mark == r.mark)
					die("%s, line %ld: individual %s has more than one genotype for marker %s",
					    fname, lineno, tok[0], tok[2]);
			}
		}
		if (d->nrec == d->caprec) {
			d->caprec = d->caprec ? 2 * d->caprec : 256;
			d->rec = xrealloc(d->rec, d->caprec * sizeof(Record));
		}
		d->rec[d->nrec++] = r;
	}
	if (ferror(in)) die("%s: read error: %s", fname, strerror(errno));
	free(line);
	if (d->nrec == 0) die("%s: no genotypes found", fname);
	if (d->pops.n < 2) die("%s: at least two populations are needed (found %d)", fname, d->pops.n);
}

/* ------------------------------------------------------------------------- */
/* Interactive prompts (release 5.0 behaviour)                                 */

static char *prompt_line(const char *prompt)
{
	static char *buf = NULL;
	static size_t cap = 0;
	long n;

	fputs(prompt, stdout);
	fflush(stdout);
	n = read_line(&buf, &cap, stdin);
	if (n == -1) {
		if (!buf) buf = xcalloc(1, 1);
		buf[0] = '\0';
		return buf;
	}
	while (n > 0 && (buf[n - 1] == '\n' || buf[n - 1] == '\r')) buf[--n] = '\0';
	return buf;
}

typedef struct {
	char *infile, *outfile, *comment;
	int print, numGen, quiet;
	long iterations;
	double alpha;
	long seed;
} Options;

static void clamp_iterations(Options *o, int verbose)
{
	if (o->iterations < MINITERATIONS) {
		if (verbose)
			printf("\n *** Current minimum number of replications is: %d.  %d replications will be carried out. \n\n",
			       MINITERATIONS, MINITERATIONS);
		o->iterations = MINITERATIONS;
	} else if (o->iterations > MAXITERATIONS) {
		if (verbose)
			printf("\n *** Current maximum number of replications is: %ld.  %ld replications will be carried out. \n\n",
			       MAXITERATIONS, MAXITERATIONS);
		o->iterations = MAXITERATIONS;
	}
}

static void interactive_options(Options *o)
{
	char *s;
	FILE *f;

	for (;;) {
		s = prompt_line("\nName of input file (RETURN for stdin): ");
		if (!*s) {
			die("reading data from stdin is not possible in interactive mode; give a file name, or use -i -");
		}
		if ((f = fopen(s, "r"))) { fclose(f); o->infile = xstrdup(s); break; }
		printf("Can't find data file named %s\n", s);
		if (feof(stdin)) die("no input file given");
	}
	for (;;) {
		s = prompt_line("Name of output file (RETURN for stdout): ");
		if (!*s) { o->outfile = NULL; break; }
		if ((f = fopen(s, "w"))) { fclose(f); o->outfile = xstrdup(s); break; }
		printf("Can't create output file named %s\n", s);
		if (feof(stdin)) die("no output file given");
	}
	s = prompt_line("Print out data? ");
	o->print = (s[0] == 'y' || s[0] == 'Y');
	s = prompt_line("Comment line to be included in output (max 100 characters): ");
	o->comment = xstrdup(s);
	if (strlen(o->comment) > 100) o->comment[100] = '\0';
	s = prompt_line("Number of generations in past: ");
	o->numGen = *s ? atoi(s) + 1 : 1;
	if (o->numGen < 1) o->numGen = 1;
	if (o->numGen > MAXGEN) {
		printf("\n *** Current maximum number of generations is: %d.\n %d generations will be considered.*** \n\n",
		       MAXGEN - 1, MAXGEN - 1);
		o->numGen = MAXGEN;
	}
	s = prompt_line("Number of replications: ");
	o->iterations = *s ? atol(s) : MINITERATIONS;
	clamp_iterations(o, 1);
	s = prompt_line("Significance level for power tests (default is 0.050000):");
	o->alpha = *s ? atof(s) : DEFAULTALPHA;
}

static void usage(FILE *f)
{
	fprintf(f,
"immanc %s -- tests for immigrant ancestry (Rannala & Mountain 1997, PNAS 94:9197)\n"
"\n"
"Usage: immanc [options] -i DATAFILE\n"
"       immanc              (no options: interactive prompts, as in release 5.0)\n"
"\n"
"  -i FILE   genotype file, one line per individual and marker:\n"
"              individual population marker allele1 allele2\n"
"            blank lines and lines starting with %% are ignored; '-' reads stdin\n"
"  -o FILE   output file (default: stdout)\n"
"  -g N      test immigrant ancestry 0..N generations in the past (default 0, max %d)\n"
"  -n N      Monte Carlo replicates per test (default %d, range %d-%ld)\n"
"  -a ALPHA  significance level for the power estimates (default %.2f)\n"
"  -s SEED   random number seed, a positive integer (default %d)\n"
"  -c TEXT   comment line to include in the output\n"
"  -d        print the data as read (recommended once, to check the input)\n"
"  -q        no progress messages\n"
"  -h        this help;  -V  version\n",
	        VERSION, MAXGEN - 1, CLI_ITERATIONS, MINITERATIONS, MAXITERATIONS, DEFAULTALPHA, DEFAULTSEED);
}

static long parse_long(const char *s, const char *what)
{
	char *end;
	errno = 0;
	long v = strtol(s, &end, 10);
	if (errno || end == s || *end) die("invalid %s: '%s'", what, s);
	return v;
}

static double parse_double(const char *s, const char *what)
{
	char *end;
	errno = 0;
	double v = strtod(s, &end);
	if (errno || end == s || *end) die("invalid %s: '%s'", what, s);
	return v;
}

/* ------------------------------------------------------------------------- */

int main(int argc, char **argv)
{
	Options o = { NULL, NULL, "", 0, 1, 0, CLI_ITERATIONS, DEFAULTALPHA, DEFAULTSEED };
	int interactive = (argc == 1);

	if (interactive)
		interactive_options(&o);
	else {
		int c;
		while ((c = getopt(argc, argv, "i:o:g:n:a:s:c:dqhV")) != -1) {
			switch (c) {
			case 'i': o.infile = optarg; break;
			case 'o': o.outfile = optarg; break;
			case 'g': {
				long g = parse_long(optarg, "number of generations (-g)");
				if (g < 0 || g > MAXGEN - 1) die("-g must be between 0 and %d", MAXGEN - 1);
				o.numGen = (int)g + 1;
				break;
			}
			case 'n':
				o.iterations = parse_long(optarg, "number of replicates (-n)");
				if (o.iterations < MINITERATIONS || o.iterations > MAXITERATIONS)
					die("-n must be between %d and %ld", MINITERATIONS, MAXITERATIONS);
				break;
			case 'a': o.alpha = parse_double(optarg, "significance level (-a)"); break;
			case 's':
				o.seed = parse_long(optarg, "seed (-s)");
				if (o.seed < 1 || o.seed > IM - 1) die("-s must be between 1 and %d", IM - 1);
				break;
			case 'c': o.comment = optarg; break;
			case 'd': o.print = 1; break;
			case 'q': o.quiet = 1; break;
			case 'h': usage(stdout); return 0;
			case 'V': printf("immanc %s\n", VERSION); return 0;
			default: usage(stderr); return EXIT_FAILURE;
			}
		}
		if (optind < argc) die("unexpected argument '%s' (see immanc -h)", argv[optind]);
		if (!o.infile) die("no data file given (use -i FILE; see immanc -h)");
		if (!(o.alpha > 0 && o.alpha < 1)) die("-a must be between 0 and 1");
	}
	idum = -o.seed;

	/* critical value: the k-th smallest simulated ratio, k = floor(n*alpha) */
	long ncrit;
	if (!(o.alpha > 0 && o.alpha < 1)) {
		printf("\n Significance level must be between 0 and 1 - set to %8.6f \n", DEFAULTALPHA);
		o.alpha = DEFAULTALPHA;
	}
#ifdef IMMANC_RELEASE5
	/* test builds only: release 5.0's critical value, as computed by the
	   1998 x87 binary (1/0.05 truncated to 19) */
	{ int fraction = (int)(1.0L / (long double)o.alpha);
	  ncrit = o.iterations / fraction; }
#else
	ncrit = (long)floor(o.iterations * o.alpha + 1e-9);
#endif
	if (ncrit < 1) {
		if (interactive || !o.quiet)
			fprintf(interactive ? stdout : stderr,
			        "\n Significance level too low given the number of iterations - set to %8.6f \n", DEFAULTALPHA);
		o.alpha = DEFAULTALPHA;
		ncrit = (long)floor(o.iterations * o.alpha + 1e-9);
	}

	FILE *infile, *outfile;
	const char *inname = o.infile;
	if (strcmp(o.infile, "-") == 0) { infile = stdin; inname = "stdin"; }
	else if (!(infile = fopen(o.infile, "r"))) die("can't open data file %s: %s", o.infile, strerror(errno));
	if (!o.outfile) outfile = stdout;
	else if (!(outfile = fopen(o.outfile, "w"))) die("can't create output file %s: %s", o.outfile, strerror(errno));

	/* progress messages: as in release 5.0, only when output goes to a file */
	FILE *progress = (outfile != stdout && !o.quiet) ? (interactive ? stdout : stderr) : NULL;
#define PROGRESS(...) do { if (progress) { fprintf(progress, __VA_ARGS__); fflush(progress); } } while (0)

	PROGRESS("\n Reading data file ... \n");
	Data d;
	read_data(infile, inname, &d);
	if (infile != stdin) fclose(infile);

	const int inds = d.inds.n, pops = d.pops.n, marks = d.marks.n, numGen = o.numGen;
	const long iterations = o.iterations;

	int *nalleles = xmalloc(marks * sizeof(int));
	for (int m = 0; m < marks; m++) nalleles[m] = d.alleles[m].n;

	int *indpop = xmalloc(inds * sizeof(int));
	int **data = xmalloc(inds * sizeof(int *));
	int (**genotype)[2] = xmalloc(inds * sizeof(*genotype));
	for (int i = 0; i < inds; i++) {
		data[i] = xcalloc(marks, sizeof(int));
		genotype[i] = xcalloc(marks, sizeof(**genotype));
	}
	for (int k = 0; k < d.nrec; k++) {
		const Record *r = &d.rec[k];
		indpop[r->ind] = r->pop;
		genotype[r->ind][r->mark][0] = r->a1;
		genotype[r->ind][r->mark][1] = r->a2;
		data[r->ind][r->mark] = 1;
	}

	/* individuals in each population, in order of first appearance */
	int *npopinds = xcalloc(pops, sizeof(int));
	int **popinds = xmalloc(pops * sizeof(int *));
	for (int i = 0; i < inds; i++) npopinds[indpop[i]]++;
	for (int g = 0; g < pops; g++) {
		popinds[g] = xmalloc(npopinds[g] * sizeof(int));
		int ii = 0;
		for (int i = 0; i < inds; i++)
			if (indpop[i] == g) popinds[g][ii++] = i;
	}

	fprintf(outfile, "\n%s\n", o.comment);
	PROGRESS("\n Writing out data ... \n");

	if (o.print) {
		fprintf(outfile, "\n Data: \n\n        Pop        Ind     Marker             Genotype \n");
		for (int g = 0; g < pops; g++)
			for (int ii = 0; ii < npopinds[g]; ii++) {
				int i = popinds[g][ii];
				for (int m = 0; m < marks; m++)
					if (data[i][m])
						fprintf(outfile, "  %10s %10s %10s %10s %10s\n", d.pops.name[g], d.inds.name[i],
						        d.marks.name[m], d.alleles[m].name[genotype[i][m][0]],
						        d.alleles[m].name[genotype[i][m][1]]);
			}
	}

	fprintf(outfile, "\n\n ********************************************************************");
	fprintf(outfile, "\n ************ immanc: testing for immigrant ancestry ****************");
	fprintf(outfile, "\n ********************************************************************\n\n");
	fprintf(outfile, "\n\n Analyses of data for %d individuals and %d polymorphisms.", inds, marks);
	fprintf(outfile, "\n\n Testing for %d generations into the past; %ld iterations per test.\n", numGen - 1, iterations);

	/* allele counts and numbers of typed individuals per population and marker */
	int ***absFreq = xmalloc(pops * sizeof(int **));
	int **indcount = xmalloc(pops * sizeof(int *));
	int **popData = xmalloc(pops * sizeof(int *));
	for (int g = 0; g < pops; g++) {
		absFreq[g] = xmalloc(marks * sizeof(int *));
		indcount[g] = xcalloc(marks, sizeof(int));
		popData[g] = xcalloc(marks, sizeof(int));
		for (int m = 0; m < marks; m++) {
			absFreq[g][m] = xcalloc(nalleles[m], sizeof(int));
			for (int ii = 0; ii < npopinds[g]; ii++) {
				int i = popinds[g][ii];
				if (data[i][m]) {
					++indcount[g][m];
					++absFreq[g][m][genotype[i][m][0]];
					++absFreq[g][m][genotype[i][m][1]];
				}
			}
			popData[g][m] = indcount[g][m] > 0;
		}
	}

	double *rGivenG = xmalloc(iterations * sizeof(double));
	double *rGivenGG = xmalloc(iterations * sizeof(double));
	double *rMixGivenG = xmalloc(iterations * sizeof(double));
	double *rGivenMix = xmalloc(iterations * sizeof(double));
	double ***power = xmalloc(pops * sizeof(double **));
	for (int g = 0; g < pops; g++) {
		power[g] = xmalloc(pops * sizeof(double *));
		for (int gg = 0; gg < pops; gg++) power[g][gg] = xcalloc(numGen, sizeof(double));
	}

	fprintf(outfile, "\n\n\n ********************************************************************\n\n\n");
	PROGRESS("\n Counting markers and calculating power for population pairs ... \n");
	fprintf(outfile, "\n Number of markers per pair of populations \n");
	fprintf(outfile, "\n First population \tSecond population\t    Markers\t");

	int geno[2];
	double randomProbg, randomProbgg, randomProbMix = 0;

	/* power of the test for each ordered pair of populations */
	for (int g = 0; g < pops; g++) {
		for (int gg = 0; gg < pops; gg++) {
			if (g == gg) continue;
			int countMarks = 0;
			for (int mixGen = 0; mixGen < numGen; mixGen++) {
				PROGRESS("\n ... populations %6s and %6s, generation %d ... \n", d.pops.name[g], d.pops.name[gg], mixGen);
				for (long iter = 0; iter < iterations; iter++) {
					rGivenG[iter] = rGivenGG[iter] = rMixGivenG[iter] = rGivenMix[iter] = 0.0;
					countMarks = 0;
					for (int m = 0; m < marks; m++) {
						if (!(popData[g][m] && popData[gg][m])) continue;
						++countMarks;
						const int *fg = absFreq[g][m], *fgg = absFreq[gg][m];
						const int ng = indcount[g][m], ngg = indcount[gg][m], k = nalleles[m];
						/* genotype drawn from pop G */
						getRandomGenotype(geno, fg, k, ng);
						randomProbg = calcProb(geno, fg, ng, k);
						randomProbgg = calcProb(geno, fgg, ngg, k);
						randomProbMix = mixProb(randomProbg, calcProbMix(geno, fg, fgg, ng, ngg, k), mixGen);
						if (randomProbgg > 0) rGivenG[iter] += log(1. * randomProbg) - log(randomProbgg);
						if (randomProbMix > 0) rMixGivenG[iter] += log(1. * randomProbg) - log(randomProbMix);
						/* genotype drawn from pop GG */
						getRandomGenotype(geno, fgg, k, ngg);
						randomProbgg = calcProb(geno, fgg, ngg, k);
						randomProbg = calcProb(geno, fg, ng, k);
						if (randomProbgg > 0) rGivenGG[iter] += log(1. * randomProbg) - log(randomProbgg);
						/* genotype drawn under immigrant ancestry */
						getRandomGenotypeMix(geno, fg, fgg, k, mixGen, ng, ngg);
						randomProbg = calcProb(geno, fg, ng, k);
						randomProbMix = mixProb(randomProbg, calcProbMix(geno, fg, fgg, ng, ngg, k), mixGen);
						if (randomProbMix > 0) rGivenMix[iter] += log(1. * randomProbg) - log(randomProbMix);
					}
				}
				sort(iterations, rGivenG);
				sort(iterations, rMixGivenG);
				sort(iterations, rGivenGG);
				sort(iterations, rGivenMix);
				power[g][gg][0] = power[g][gg][mixGen] = 1.0;
				for (long iter = iterations - 1; iter >= 0; iter--) {
					if (mixGen > 0 && GT(rGivenMix[iter], rMixGivenG[ncrit - 1]))
						power[g][gg][mixGen] = iter * 1. / iterations;
					if (GT(rGivenGG[iter], rGivenG[ncrit - 1]))
						power[g][gg][0] = iter * 1. / iterations;
				}
			}
			if (g < gg)
				fprintf(outfile, "\n   %10s           %10s            %10d", d.pops.name[g], d.pops.name[gg], countMarks);
		}
	}

	fprintf(outfile, "\n\n\n ********************************************************************\n\n\n");
	fprintf(outfile, "\n Power of likelihood ratio tests for each pair of populations, significance level = %6.4f", o.alpha);
	for (int mixGen = 0; mixGen < numGen; mixGen++) {
		if (mixGen == 0) fprintf(outfile, "\n\n Generation 0, (no mixture):\n");
		else fprintf(outfile, "\n\n Mixture generation %d:\n", mixGen);
		for (int g = 0; g < pops; g++) {
			fprintf(outfile, "\n %5s  ", d.pops.name[g]);
			for (int gg = 0; gg < pops; gg++)
				if (g == gg) fprintf(outfile, "    -    ");
				else fprintf(outfile, " %6.4f  ", power[g][gg][mixGen]);
		}
	}
	fprintf(outfile, "\n\n\n ********************************************************************\n\n\n");

	/* each individual: observed log likelihood ratio, its significance, and
	   power, against each other population as source of immigrant ancestry */
	PROGRESS("\n Starting analyses for individuals ... \n");
	fprintf(outfile, "\n Individual     Sample     Source  MixGen  ObsRatio    Alpha      Power*  Markers");
	for (int mixGen = 0; mixGen < numGen; ++mixGen)
		for (int g = 0; g < pops; g++) {
			PROGRESS("\n Generation %d, population %d ... \n", mixGen, g);
			for (int ii = 0; ii < npopinds[g]; ii++) {
				int i = popinds[g][ii];
				fprintf(outfile, "\n");
				PROGRESS("\n ... individual %10s ... \n", d.inds.name[i]);
				for (int gg = 0; gg < pops; gg++) {
					if (g == gg) continue;
					double LogRatio = 0.0, LogRatioMix = 0.0, probPopG, probPopGG, probPopMix;
					int countMarks = 0;
					for (long iter = 0; iter < iterations; iter++)
						rGivenG[iter] = rGivenGG[iter] = rMixGivenG[iter] = rGivenMix[iter] = 0.0;
					for (int m = 0; m < marks; m++) {
						if (!(data[i][m] && popData[gg][m])) continue;
						++countMarks;
						const int *fg = absFreq[g][m], *fgg = absFreq[gg][m];
						const int ng = indcount[g][m], ngg = indcount[gg][m], k = nalleles[m];
						probPopG = calcProb(genotype[i][m], fg, ng, k);
						probPopGG = calcProb(genotype[i][m], fgg, ngg, k);
						LogRatio += log(1.0 * probPopG) - log(probPopGG);
						if (mixGen > 0) {
							probPopMix = mixProb(probPopG, calcProbMix(genotype[i][m], fg, fgg, ng, ngg, k), mixGen);
							LogRatioMix += log(1.0 * probPopG) - log(probPopMix);
						}
						for (long iter = 0; iter < iterations; iter++) {
							/* genotype drawn from pop G */
							getRandomGenotype(geno, fg, k, ng);
							randomProbg = calcProb(geno, fg, ng, k);
							randomProbgg = calcProb(geno, fgg, ngg, k);
							if (mixGen > 0)
								randomProbMix = mixProb(randomProbg, calcProbMix(geno, fg, fgg, ng, ngg, k), mixGen);
							if (randomProbg > 0) rGivenG[iter] += log(1. * randomProbg) - log(randomProbgg);
							if (randomProbg > 0 && mixGen > 0) rMixGivenG[iter] += log(1. * randomProbg) - log(randomProbMix);
							/* genotype drawn from pop GG */
							getRandomGenotype(geno, fgg, k, ngg);
							randomProbgg = calcProb(geno, fgg, ngg, k);
							randomProbg = calcProb(geno, fg, ng, k);
							if (randomProbg > 0) rGivenGG[iter] += log(1. * randomProbg) - log(randomProbgg);
							/* genotype drawn under immigrant ancestry */
							if (mixGen > 0) {
								getRandomGenotypeMix(geno, fg, fgg, k, mixGen, ng, ngg);
								randomProbg = calcProb(geno, fg, ng, k);
								randomProbMix = mixProb(randomProbg, calcProbMix(geno, fg, fgg, ng, ngg, k), mixGen);
								if (randomProbg > 0) rGivenMix[iter] += log(1. * randomProbg) - log(randomProbMix);
							}
						}
					}
					sort(iterations, rGivenG);
					sort(iterations, rMixGivenG);
					sort(iterations, rGivenGG);
					sort(iterations, rGivenMix);

					double pvalue = 1.0, pvalueMix = 1.0;
					power[g][gg][0] = power[g][gg][mixGen] = 1.0;
					for (long iter = iterations - 1; iter >= 0; iter--) {
						if (GT(rGivenG[iter], LogRatio)) pvalue = iter * 1. / iterations;
						if (GT(rMixGivenG[iter], LogRatioMix)) pvalueMix = iter * 1. / iterations;
						if (GT(rGivenGG[iter], rGivenG[ncrit - 1])) power[g][gg][0] = iter * 1. / iterations;
						if (GT(rGivenMix[iter], rMixGivenG[ncrit - 1])) power[g][gg][mixGen] = iter * 1. / iterations;
					}
					fprintf(outfile, "\n");
					fprintf(outfile, "%10s %10s %10s      %d    %7.4f    %7.4f    %7.4f     %d", d.inds.name[i],
					        d.pops.name[g], d.pops.name[gg], mixGen, mixGen == 0 ? LogRatio : LogRatioMix,
					        mixGen == 0 ? pvalue : pvalueMix, power[g][gg][mixGen], countMarks);
					/* flag ratios below the 1st (**) and 5th (*) percentiles */
					const double *null = mixGen == 0 ? rGivenG : rMixGivenG;
					double obs = mixGen == 0 ? LogRatio : LogRatioMix;
					if (GT(null[iterations / 100 - 1], obs)) fprintf(outfile, "  **");
					else if (GT(null[iterations / 20 - 1], obs)) fprintf(outfile, "  *");
				}
			}
		}

	fprintf(outfile, "\n\n * Significance level for power tests is: %6.4f\n", o.alpha);
	fprintf(outfile, "\n\n\n ********************************************************************");
	fprintf(outfile, "\n ****************** end of output for immanc ************************");
	fprintf(outfile, "\n ********************************************************************\n\n");

	if (outfile != stdout) {
		if (fclose(outfile) != 0) die("error writing %s: %s", o.outfile, strerror(errno));
		PROGRESS("\n\n\n Immanc has completed its run successfully. \n\n\n");
	} else if (fflush(stdout) != 0)
		die("error writing output: %s", strerror(errno));
#ifdef _WIN32
	/* started by double-clicking: keep the console window open */
	if (interactive && _isatty(_fileno(stdin)))
		prompt_line("\nPress RETURN to close this window. ");
#endif
	return 0;
}
