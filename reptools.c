/*  File: reptools.c
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2026
 *-------------------------------------------------------------------
 * Description: tools that act on repeat .1lib and .1rep files, as subcommands
 *   horlib: mark the entries of a satellite library that are multimers (higher-order repeats) of
 *           other entries, so that satscan no longer scans with them
 *   gff3:   write the annotation in a .1rep file as GFF3
 * Exported functions: none
 * HISTORY:
 * Last edited: Oct 27 18:04 2026 (claude)
 * Created: Tue Oct 27 16:30:00 2026 (claude)
 *-------------------------------------------------------------------
 */

#include "alntools.h" // for VERSION
#include "onerep.h"   // for the .1lib and .1rep schema
#include "array.h"
#include "dict.h"
#include <string.h>
#include <unistd.h>   // for getpid(), access(), unlink()

/************ horlib ************/

// An entry of the library, with all its lines, so that it can be written back
typedef struct {
  int   len ;
  char *seq ;	// as in the file
  char *id ;	// its I line, or as satscan names it, Satellite-<n>
  char *type ;	// its Y line, or 0
  bool  hasX ; I64 x ;
  char *tsd ;	// its U line, or 0
  bool  isSat ;	// its type is Satellite, so satscan scans with it
  bool  hasId ;	// it has its own I line
} Entry ;

// the best match of query i on the triple of target j: its longest single match, and the union of all of them
typedef struct { int i, j ; I64 longest ; Array aInt ; } Cover ;

static char *horlibUsage =
  "Usage: reptools horlib [options] <XXX.1lib>\n"
  "  Marks the library entries that are multimers, such as higher-order repeats (HORs), of shorter entries,\n"
  "  so that satscan no longer scans with them: their type (Y) Satellite becomes HOR-<n>_x_<id>, where n\n"
  "  is the number of copies of the entry <id> they are made of. Each Satellite entry is written three times\n"
  "  head to tail into a target fasta file, which satscan scans with the library. Entry j is a multimer of a\n"
  "  shorter entry i if a single match of i covers at least two copies of j in j's target, j is at least\n"
  "  1.5 times as long as i, and i is not itself marked; n is the nearest whole number to their ratio.\n"
  "  Entries are taken from shortest to longest, so an entry is only marked if one that stays a Satellite\n"
  "  explains it.\n"
  "  By default the library file is replaced by the new one.\n"
  "  Options:\n"
  "    -o <file_name>   write the new library to this file, leaving the old one\n"
  "    -keep            keep the target fasta file and satscan's .1rep file, named <XXX>.horlib.<pid>.fa\n"
  "                     and .1rep, next to the library [by default they are removed]\n"
  "    -allowSplits     count the union of all the matches of i to j's target, not just the longest\n"
  "    -T <n>           number of threads for satscan [8]\n" ;

// the satscan binary: the one next to this program if there is one, else from PATH
static char *satscanPath (char *argv0)
{
  static char path[4096] ;
  char *slash = strrchr (argv0, '/') ;
  if (slash && slash - argv0 + 8 < (int) sizeof(path))
    { int n = slash - argv0 + 1 ;
      memcpy (path, argv0, n) ; strcpy (path + n, "satscan") ;
      if (!access (path, X_OK)) return path ;
    }
  return "satscan" ;
}

// the length covered by the union of a set of intervals, each a pair of I64 start, end
static I64 unionLength (Array a)
{
  int n = arrayMax(a) / 2 ;
  I64 *x = arrp(a,0,I64) ;
  for (int k = 1 ; k < n ; ++k) // insertion sort by start: there are few
    for (int m = k ; m > 0 && x[2*m] < x[2*m-2] ; --m)
      { I64 s = x[2*m], e = x[2*m+1] ; x[2*m] = x[2*m-2] ; x[2*m+1] = x[2*m-1] ; x[2*m-2] = s ; x[2*m-1] = e ; }
  I64 total = 0, s = -1, e = -1 ;
  for (int k = 0 ; k < n ; ++k)
    if (x[2*k] > e) { if (e > s) total += e - s ; s = x[2*k] ; e = x[2*k+1] ; }
    else if (x[2*k+1] > e) e = x[2*k+1] ;
  if (e > s) total += e - s ;
  return total ;
}

static Array aEntrySort ; // for entryLenCompare(): entries by length, then index
static int entryLenCompare (const void *a, const void *b)
{ int x = *(const int*)a, y = *(const int*)b ;
  int lx = arrp(aEntrySort,x,Entry)->len, ly = arrp(aEntrySort,y,Entry)->len ;
  return lx < ly ? -1 : lx > ly ? 1 : x - y ;
}

static char *strDup (const char *s) { char *t = new (strlen(s)+1, char) ; strcpy (t, s) ; return t ; }

static int horlib (int argc, char *argv[], char *argv0)
{
  char *outFileName = 0 ;
  bool isKeep = false, isAllowSplits = false ;
  int nThread = 8 ;

  while (argc && **argv == '-')
    if (!strcmp (*argv, "-o") && argc > 1) { outFileName = argv[1] ; argc -= 2 ; argv += 2 ; }
    else if (!strcmp (*argv, "-keep")) { isKeep = true ; --argc ; ++argv ; }
    else if (!strcmp (*argv, "-allowSplits")) { isAllowSplits = true ; --argc ; ++argv ; }
    else if (!strcmp (*argv, "-T") && argc > 1)
      { nThread = atoi (argv[1]) ; argc -= 2 ; argv += 2 ;
	if (nThread <= 0) die ("bad number of threads %s\n%s", argv[-1], horlibUsage) ;
      }
    else die ("unknown option %s\n%s", *argv, horlibUsage) ;
  if (argc != 1) { fprintf (stderr, "%s", horlibUsage) ; exit (argc ? 1 : 0) ; }
  char *libFileName = *argv ;

  // read the library
  OneSchema *schema = oneSchemaCreateFromText (repeatSchemaText) ;
  OneFile *ofOld = oneFileOpenRead (libFileName, schema, "lib", 1) ;
  if (!ofOld) die ("failed to open %s as a .1lib file", libFileName) ;
  Array aEntry = arrayCreate (256, Entry) ;
  int nSat = 0 ;
  if (oneGoto (ofOld, 'S', 1))
    { oneReadLine (ofOld) ;
      while (ofOld->lineType == 'S')
	{ Entry *e = arrayp (aEntry, arrayMax(aEntry), Entry) ;
	  e->len = oneLen(ofOld) ;
	  e->seq = new (e->len, char) ; memcpy (e->seq, oneDNAchar(ofOld), e->len) ;
	  while (oneReadLine (ofOld) && ofOld->lineType != 'S')
	    switch (ofOld->lineType)
	      {
	      case 'I': if (!e->id) { e->id = strDup (oneString(ofOld)) ; e->hasId = true ; } break ;
	      case 'Y': if (!e->type) e->type = strDup (oneString(ofOld)) ; break ;
	      case 'X': e->hasX = true ; e->x = oneInt(ofOld,0) ; break ;
	      case 'U': if (!e->tsd) e->tsd = strDup (oneString(ofOld)) ; break ;
	      }
	  e->isSat = !e->type || !strncmp (e->type, "Satellite", 9) ; // as satscan decides
	  if (!e->id) // as satscan names it
	    { char buf[32] ; sprintf (buf, "Satellite-%d", (int)arrayMax(aEntry)) ; e->id = strDup (buf) ; }
	  if (e->isSat) ++nSat ;
	}
    }
  int nEntry = arrayMax(aEntry) ;
  fprintf (stderr, "read %d entries from %s, %d of them Satellite\n", nEntry, libFileName, nSat) ;
  if (nSat < 2) die ("need at least two Satellite entries to look for multimers") ;
  DICT *idDict = dictCreate (nEntry) ; int *idEntry = new (nEntry, int) ; // satellite ids to entries
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ; U32 k ;
      if (!e->isSat) continue ;
      if (dictAdd (idDict, e->id, &k)) idEntry[k] = j ;
      else die ("Satellite id %s is used by more than one entry, so satscan's matches can't be traced", e->id) ;
    }

  // write the target: each Satellite entry three times head to tail, named by its index
  char base[4096] ;
  { int n = strlen (libFileName) ;
    if (n > 5 && !strcmp (libFileName + n - 5, ".1lib")) n -= 5 ;
    if (n + 64 > (int) sizeof(base)) die ("library file name %s is too long", libFileName) ;
    sprintf (base, "%.*s.horlib.%d", n, libFileName, (int) getpid ()) ;
  }
  char targetFileName[4200], repFileName[4200] ;
  sprintf (targetFileName, "%s.fa", base) ; sprintf (repFileName, "%s.1rep", base) ;
  FILE *f = fopen (targetFileName, "w") ;
  if (!f) die ("failed to open target file %s", targetFileName) ;
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ;
      if (!e->isSat) continue ;
      fprintf (f, ">%d\n", j) ;
      for (int k = 0 ; k < 3 ; ++k) fwrite (e->seq, 1, e->len, f) ;
      fputc ('\n', f) ;
    }
  if (fclose (f)) die ("failed to write target file %s", targetFileName) ;

  // scan it with the library
  char command[16384] ;
  snprintf (command, sizeof(command), "%s -allowOverlaps -minCopyN50 0 -T %d -1 '%s' '%s' '%s'",
	    satscanPath (argv0), nThread, repFileName, libFileName, targetFileName) ;
  fprintf (stderr, "running: %s\n", command) ;
  int status = system (command) ;
  if (status) die ("satscan failed, status %d", status) ;
  timeUpdate (stderr) ;

  // read the matches: for each pair of query i and target j, the longest single match, and all of them
  OneFile *ofRep = oneFileOpenRead (repFileName, schema, "rep", 1) ;
  if (!ofRep) die ("failed to open satscan's output %s", repFileName) ;
  Array aTarget = arrayCreate (nSat, int) ; // the entry of each target sequence, in order
  Array aQuery = arrayCreate (nSat, int) ;  // the entry of each library I object of the .1rep, from 1
  array(aQuery, 0, int) = -1 ;
  DICT *pairDict = dictCreate (1024) ; Array aCover = arrayCreate (1024, Cover) ;
  I64 mTarget = -1, mStart = 0, mEnd = 0 ;
  int nMatch = 0 ;
  while (oneReadLine (ofRep))
    switch (ofRep->lineType)
      {
      case 'S': array(aTarget, arrayMax(aTarget), int) = atoi (oneString(ofRep)) ; break ;
      case 'I':
	{ U32 k ;
	  if (!dictFind (idDict, oneString(ofRep), &k)) die ("satscan reported unknown query %s", oneString(ofRep)) ;
	  array(aQuery, arrayMax(aQuery), int) = idEntry[k] ;
	}
	break ;
      case 'M': mTarget = oneInt(ofRep,0) ; mStart = oneInt(ofRep,1) ; mEnd = oneInt(ofRep,2) ; break ;
      case 'T':
	{ I64 q = oneInt(ofRep,1) ;
	  if (mTarget < 0 || mTarget >= arrayMax(aTarget) || q < 1 || q >= arrayMax(aQuery))
	    die ("bad match in satscan's output %s", repFileName) ;
	  int i = arr(aQuery, q, int), j = arr(aTarget, mTarget, int) ;
	  mTarget = -1 ;
	  if (i == j) break ; // a self-match
	  ++nMatch ;
	  char key[32] ; sprintf (key, "%d_%d", i, j) ;
	  U32 k ; Cover *c ;
	  if (dictAdd (pairDict, key, &k))
	    { c = arrayp (aCover, k, Cover) ; c->i = i ; c->j = j ; c->longest = 0 ; c->aInt = arrayCreate (8, I64) ; }
	  else c = arrp (aCover, k, Cover) ;
	  if (mEnd - mStart > c->longest) c->longest = mEnd - mStart ;
	  array(c->aInt, arrayMax(c->aInt), I64) = mStart ; array(c->aInt, arrayMax(c->aInt), I64) = mEnd ;
	}
	break ;
      }
  oneFileClose (ofRep) ;
  fprintf (stderr, "satscan found %d matches between different entries, of %d pairs\n", nMatch, (int)arrayMax(aCover)) ;

  // for each target, the pairs covering two copies of it, by query
  Array *aBy = new0 (nEntry, Array) ; // for each target entry j, its Cover indices with enough cover
  for (int k = 0 ; k < arrayMax(aCover) ; ++k)
    { Cover *c = arrp(aCover,k,Cover) ;
      I64 cover = isAllowSplits ? unionLength (c->aInt) : c->longest ;
      c->longest = cover ; // from here on, the cover counted
      if (cover >= 2 * (I64) arrp(aEntry,c->j,Entry)->len)
	{ if (!aBy[c->j]) aBy[c->j] = arrayCreate (4, int) ;
	  array(aBy[c->j], arrayMax(aBy[c->j]), int) = k ;
	}
    }

  // decide, from shortest to longest, so that a query's own status is known before it explains others
  int *order = new (nEntry, int), nOrder = 0 ;
  for (int j = 0 ; j < nEntry ; ++j) if (arrp(aEntry,j,Entry)->isSat) order[nOrder++] = j ;
  aEntrySort = aEntry ;
  qsort (order, nOrder, sizeof(int), entryLenCompare) ;
  int *explainer = new (nEntry, int), *copies = new0 (nEntry, int) ; // explainer[j] >= 0 if j is marked
  for (int j = 0 ; j < nEntry ; ++j) explainer[j] = -1 ;
  int nMarked = 0 ;
  for (int r = 0 ; r < nOrder ; ++r)
    { int j = order[r] ; Entry *ej = arrp(aEntry,j,Entry) ;
      if (!aBy[j]) continue ;
      int best = -1 ; I64 bestCover = 0 ; int bestN = 0 ;
      for (int m = 0 ; m < arrayMax(aBy[j]) ; ++m)
	{ Cover *c = arrp(aCover, arr(aBy[j],m,int), Cover) ;
	  Entry *ei = arrp(aEntry,c->i,Entry) ;
	  if (ei->len > ej->len) continue ; // a longer query can't explain a shorter target
	  double ratio = (double) ej->len / ei->len ;
	  int n = (int) (ratio + 0.5) ;
	  if (n < 2)
	    { fprintf (stderr, "  %s (%d) is %.2f copies of %s (%d), %lld of %d bp covered: less than 1.5, not marked\n",
		       ej->id, ej->len, ratio, ei->id, ei->len, (long long)c->longest, 3*ej->len) ;
	      continue ;
	    }
	  if (explainer[c->i] >= 0)
	    { fprintf (stderr, "  %s (%d) is %.2f copies of %s (%d), %lld of %d bp covered, but %s is itself marked\n",
		       ej->id, ej->len, ratio, ei->id, ei->len, (long long)c->longest, 3*ej->len, ei->id) ;
	      continue ;
	    }
	  if (c->longest > bestCover || (c->longest == bestCover && ei->len < arrp(aEntry,best,Entry)->len))
	    { best = c->i ; bestCover = c->longest ; bestN = n ; }
	}
      if (best >= 0)
	{ explainer[j] = best ; copies[j] = bestN ; ++nMarked ;
	  Entry *ei = arrp(aEntry,best,Entry) ;
	  fprintf (stderr, "  %s (%d) marked HOR-%d_x_%s (%d), %.2f copies, %lld of %d bp covered\n",
		   ej->id, ej->len, bestN, ei->id, ei->len, (double) ej->len / ei->len, (long long)bestCover, 3*ej->len) ;
	}
    }
  fprintf (stderr, "marked %d of %d Satellite entries as multimers\n", nMarked, nSat) ;

  // write the new library, to a temporary file renamed at the end if it replaces the old one
  char tmpFileName[4200] ;
  if (outFileName) strcpy (tmpFileName, "") ;
  else sprintf (tmpFileName, "%s.tmp.1lib", base) ;
  char *writeName = outFileName ? outFileName : tmpFileName ;
  OneFile *ofNew = oneFileOpenWriteNew (writeName, schema, "lib", true, 1) ;
  if (!ofNew) die ("failed to open %s to write", writeName) ;
  oneInheritProvenance (ofNew, ofOld) ;
  oneInheritReference (ofNew, ofOld) ;
  oneAddProvenance (ofNew, "reptools", VERSION, getCommandLine()) ;
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ;
      oneWriteLine (ofNew, 'S', e->len, e->seq) ;
      if (e->hasId) oneWriteLine (ofNew, 'I', strlen(e->id), e->id) ;
      if (explainer[j] >= 0)
	{ char *idi = arrp(aEntry,explainer[j],Entry)->id ;
	  char *type = new (strlen(idi) + 32, char) ;
	  sprintf (type, "HOR-%d_x_%s", copies[j], idi) ;
	  oneWriteLine (ofNew, 'Y', strlen(type), type) ;
	  newFree (type, strlen(idi) + 32, char) ;
	}
      else if (e->type) oneWriteLine (ofNew, 'Y', strlen(e->type), e->type) ;
      if (e->hasX) { oneInt(ofNew,0) = e->x ; oneWriteLine (ofNew, 'X', 0, 0) ; }
      if (e->tsd) oneWriteLine (ofNew, 'U', strlen(e->tsd), e->tsd) ;
    }
  oneFileClose (ofNew) ;
  oneFileClose (ofOld) ;
  if (!outFileName && rename (tmpFileName, libFileName))
    die ("failed to replace %s by %s", libFileName, tmpFileName) ;
  fprintf (stderr, "wrote %s\n", outFileName ? outFileName : libFileName) ;

  if (!isKeep) { unlink (targetFileName) ; unlink (repFileName) ; }
  else fprintf (stderr, "kept %s and %s\n", targetFileName, repFileName) ;

  // tidy up
  for (int k = 0 ; k < arrayMax(aCover) ; ++k) arrayDestroy (arrp(aCover,k,Cover)->aInt) ;
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ;
      newFree (e->seq, e->len, char) ;
      if (e->id) newFree (e->id, strlen(e->id)+1, char) ;
      if (e->type) newFree (e->type, strlen(e->type)+1, char) ;
      if (e->tsd) newFree (e->tsd, strlen(e->tsd)+1, char) ;
      if (aBy[j]) arrayDestroy (aBy[j]) ;
    }
  arrayDestroy (aEntry) ; arrayDestroy (aCover) ; arrayDestroy (aTarget) ; arrayDestroy (aQuery) ;
  dictDestroy (idDict) ; dictDestroy (pairDict) ;
  newFree (idEntry, nEntry, int) ; newFree (aBy, nEntry, Array) ; newFree (order, nEntry, int) ;
  newFree (explainer, nEntry, int) ; newFree (copies, nEntry, int) ;
  oneSchemaDestroy (schema) ;
  return 0 ;
}

/************ gff3 ************/

// GFF3 of a .1rep: see gff3Usage and the README for the layout

typedef struct { char *name ; I64 len ; char *type ; I64 x ; } LibEntry ;

typedef struct {
  I64   seq, start, end ;
  int   B ;                 // -1 if none
  I64   li, la, lb ;        // L line: library index (0 if none), library span
  bool  isRC ;
  Array gaps ;              // E: I64 start,end pairs (0 if none)
  I64   tLen, tLib ;        // T: unit length, library index (tLen 0 if none)
  int   nParse ;            // P length (-1 if none)
} Part ;

typedef struct {
  bool  isM ;               // opened by an m line
  I64   nExpect ;           // m's count
  I64   seq, start, end ;   // m's span
  char *id ;                // i, or 0
  I64   tsd ;               // D, 0 if none
  Array parts ;             // of Part
} Group ;

static Array    aSeqName, aSeqLen ;   // char*, I64
static Array    aLib ;                // LibEntry, 0-based (library index - 1)
static char    *source = 0 ;
static FILE    *out ;
static I64      nAuto = 0 ;           // for identifiers of groups without i
static I64      nFeat[8] ;            // counts for the summary: see featName
static char    *featName[8] = { "repeat_region", "target_site_duplication", "LTR_retrotransposon",
				"five_prime_LTR", "three_prime_LTR", "satellite_DNA", "other", 0 } ;

/************ GFF3 output helpers ************/

// write s with the GFF3 attribute-value escapes (column 9): ; = & , % and controls
static void putEsc (const char *s)
{
  for ( ; *s ; ++s)
    if (*s == ';' || *s == '=' || *s == '&' || *s == ',' || *s == '%' || (U8)*s < 0x20 || *s == 0x7f)
      fprintf (out, "%%%02X", (U8)*s) ;
    else
      fputc (*s, out) ;
}

static int featIndex (const char *type)
{ for (int k = 0 ; featName[k] ; ++k) if (!strcmp (featName[k], type)) return k ;
  return 6 ;
}

// columns 1-8; start, end 0-based half-open; score < 0 for '.'
static void putCols (I64 seq, const char *type, I64 start, I64 end, double score, char strand)
{
  putEsc (arr(aSeqName, seq, char*)) ;
  fprintf (out, "\t") ; putEsc (source) ;
  fprintf (out, "\t%s\t%lld\t%lld\t", type, (long long)start + 1, (long long)end) ;
  if (score >= 0) fprintf (out, "%.1f", score) ; else fputc ('.', out) ;
  fprintf (out, "\t%c\t.\t", strand) ;
  ++nFeat[featIndex (type)] ;
}

static void putAttr (bool *first, const char *key, const char *value)
{ fprintf (out, "%s%s=", *first ? "" : ";", key) ; putEsc (value) ; *first = false ; }

static void putIdAttr (bool *first, const char *key, const char *prefix, const char *id, const char *suffix)
{ fprintf (out, "%s%s=", *first ? "" : ";", key) ;
  if (prefix) putEsc (prefix) ;
  putEsc (id) ;
  if (suffix) putEsc (suffix) ;
  *first = false ;
}

// the library entry of a part: from L, else from T; 0 if none
static LibEntry *partLib (Part *p)
{
  I64 i = p->li ? p->li : p->tLib ;
  return (i >= 1 && i <= arrayMax(aLib)) ? arrp(aLib, i-1, LibEntry) : 0 ;
}

// the attributes shared by an annotated feature: Name, Classification, Target, ...
static void putPartAttrs (bool *first, Part *p, I64 la, I64 lb, bool withExcised)
{
  LibEntry *e = partLib (p) ;
  if (e) putAttr (first, "Name", e->name) ;
  if (e && e->type) putAttr (first, "Classification", e->type) ;
  if (p->B >= 0) { fprintf (out, "%sIdentity=%.3f", *first ? "" : ";", p->B / 1000.0) ; *first = false ; }
  if (e && lb > la)
    { fprintf (out, "%sTarget=", *first ? "" : ";") ; putEsc (e->name) ;
      fprintf (out, " %lld %lld", (long long)la + 1, (long long)lb) ; *first = false ;
    }
  if (p->tLen > 0)
    { fprintf (out, "%sunit_length=%lld", *first ? "" : ";", (long long)p->tLen) ; *first = false ;
      if (p->nParse >= 0) fprintf (out, ";copies=%d", p->nParse + 1) ;
    }
  if (withExcised && p->gaps && arrayMax(p->gaps))
    { fprintf (out, "%sexcised=", *first ? "" : ";") ;
      for (int j = 0 ; j < arrayMax(p->gaps) ; j += 2)
	fprintf (out, "%s%lld-%lld", j ? "," : "", (long long)arr(p->gaps, j, I64) + 1,
		 (long long)arr(p->gaps, j+1, I64)) ;
      *first = false ;
    }
}

static const char *partType (Part *p)
{
  LibEntry *e = partLib (p) ;
  if (p->tLen > 0 || (e && e->type && !strncmp (e->type, "Satellite", 9))) return "satellite_DNA" ;
  if (e && e->type && !strncmp (e->type, "LTR", 3)) return "LTR_retrotransposon" ;
  return "repeat_region" ;
}

static void putRound (bool *first, const char *id)
{
  int r, n ;
  if (id && sscanf (id, "r%d_%n", &r, &n) == 1 && n > 0)
    { fprintf (out, "%sdetection_round=%d", *first ? "" : ";", r) ; *first = false ; }
}

static double partScore (Part *p) { return p->B >= 0 ? p->B / 10.0 : -1 ; }

// TSD length k usable on [start,end) of sequence seq: 0 if it would leave the sequence
static I64 tsdFits (I64 k, I64 seq, I64 start, I64 end)
{ return (k > 0 && start - k >= 0 && end + k <= arr(aSeqLen, seq, I64)) ? k : 0 ; }

// the repeat_region [start-k, end+k) that holds an element and its TSDs
static void putRegion (I64 seq, I64 start, I64 end, I64 k, char strand, const char *id)
{
  bool first = true ;
  putCols (seq, "repeat_region", start - k, end + k, -1, strand) ;
  putIdAttr (&first, "ID", "repeat_region_", id, 0) ;
  fputc ('\n', out) ;
}

static void putTsd (I64 seq, I64 a, I64 b, char strand, const char *id)
{
  bool first = true ;
  putCols (seq, "target_site_duplication", a, b, -1, strand) ;
  putIdAttr (&first, "Parent", "repeat_region_", id, 0) ;
  fputc ('\n', out) ;
}

/************ writing one group ************/

static bool isElement (Group *g)
{
  if (!g->isM || arrayMax(g->parts) != 3) return false ;
  Part *p = arrp(g->parts, 0, Part) ;
  if (p[0].end != p[1].start || p[1].end != p[2].start) return false ;
  if (p[0].start != g->start || p[2].end != g->end) return false ;
  LibEntry *e = partLib (&p[0]) ;
  return !e || !e->type || !strncmp (e->type, "LTR", 3) ;
}

static void writeElement (Group *g, const char *id)
{
  Part *p = arrp(g->parts, 0, Part) ;
  char strand = p[0].isRC ? '-' : '+' ;
  I64 s = g->start, e = g->end, k = tsdFits (g->tsd, g->seq, s, e) ;
  bool first ;

  // the element's library span is the union of its parts' spans
  I64 la = 0, lb = 0 ;
  for (int j = 0 ; j < 3 ; ++j)
    if (p[j].lb > p[j].la)
      { if (lb == 0 || p[j].la < la) la = p[j].la ; if (p[j].lb > lb) lb = p[j].lb ; }
  // and its excised intervals are its parts'
  Part all = p[1] ;
  all.gaps = arrayCreate (16, I64) ;
  for (int j = 0 ; j < 3 ; ++j)
    if (p[j].gaps)
      for (int i = 0 ; i < arrayMax(p[j].gaps) ; ++i)
	array(all.gaps, arrayMax(all.gaps), I64) = arr(p[j].gaps, i, I64) ;

  putRegion (g->seq, s, e, k, strand, id) ;
  if (k) putTsd (g->seq, s - k, s, strand, id) ;

  putCols (g->seq, "LTR_retrotransposon", s, e, partScore (&p[0]), strand) ;
  first = true ;
  putIdAttr (&first, "ID", 0, id, 0) ;
  putIdAttr (&first, "Parent", "repeat_region_", id, 0) ;
  putPartAttrs (&first, &all, la, lb, true) ;
  putRound (&first, id) ;
  if (g->tsd > 0) fprintf (out, ";tsd_length=%lld", (long long)g->tsd) ;
  fputc ('\n', out) ;

  for (int j = 0 ; j < 3 ; j += 2)   // the genome-left and -right LTRs
    { bool is5 = (j == 0) != (strand == '-') ;
      putCols (g->seq, is5 ? "five_prime_LTR" : "three_prime_LTR", p[j].start, p[j].end,
	       -1, strand) ;
      first = true ;
      putIdAttr (&first, "ID", 0, id, is5 ? "_LTR5" : "_LTR3") ;
      putIdAttr (&first, "Parent", 0, id, 0) ;
      LibEntry *le = partLib (&p[j]) ;
      if (le && p[j].lb > p[j].la)
	{ fprintf (out, ";Target=") ; putEsc (le->name) ;
	  fprintf (out, " %lld %lld", (long long)p[j].la + 1, (long long)p[j].lb) ;
	}
      if (p[j].gaps && arrayMax(p[j].gaps))
	{ fprintf (out, ";excised=") ;
	  for (int i = 0 ; i < arrayMax(p[j].gaps) ; i += 2)
	    fprintf (out, "%s%lld-%lld", i ? "," : "", (long long)arr(p[j].gaps, i, I64) + 1,
		     (long long)arr(p[j].gaps, i+1, I64)) ;
	}
      fputc ('\n', out) ;
    }

  if (k) putTsd (g->seq, e, e + k, strand, id) ;
  arrayDestroy (all.gaps) ;
}

// one feature for part p, as a child of parent (or top level if parent == 0)
static void writePart (Part *p, const char *id, const char *parentPrefix, const char *parent, I64 tsd)
{
  bool first = true ;
  putCols (p->seq, partType (p), p->start, p->end, partScore (p), p->isRC ? '-' : '+') ;
  putIdAttr (&first, "ID", 0, id, 0) ;
  if (parent) putIdAttr (&first, "Parent", parentPrefix, parent, 0) ;
  putPartAttrs (&first, p, p->la, p->lb, true) ;
  putRound (&first, id) ;
  if (tsd > 0) fprintf (out, ";tsd_length=%lld", (long long)tsd) ;
  fputc ('\n', out) ;
}

static void writeGroup (Group *g)
{
  int n = arrayMax (g->parts) ;
  if (!n) return ;
  char autoId[64], *id = g->id ;
  if (!id) { snprintf (autoId, sizeof(autoId), "rep_%lld", (long long)++nAuto) ; id = autoId ; }

  if (isElement (g)) { writeElement (g, id) ; return ; }

  if (n == 1)                         // single: wrapped with its TSDs if it has a D
    { Part *p = arrp(g->parts, 0, Part) ;
      I64 k = tsdFits (g->tsd, p->seq, p->start, p->end) ;
      char strand = p->isRC ? '-' : '+' ;
      if (k)
	{ putRegion (p->seq, p->start, p->end, k, strand, id) ;
	  putTsd (p->seq, p->start - k, p->start, strand, id) ;
	  writePart (p, id, "repeat_region_", id, g->tsd) ;
	  putTsd (p->seq, p->end, p->end + k, strand, id) ;
	}
      else writePart (p, id, 0, 0, g->tsd) ;
      return ;
    }

  // cluster: a repeat_region over its members, then each member
  I64 s = arrp(g->parts, 0, Part)->start, e = arrp(g->parts, 0, Part)->end ;
  for (int j = 1 ; j < n ; ++j)
    { Part *p = arrp(g->parts, j, Part) ;
      if (p->start < s) s = p->start ;
      if (p->end > e) e = p->end ;
    }
  if (g->isM) { if (g->start < s) s = g->start ; if (g->end > e) e = g->end ; }
  bool first = true ;
  putCols (arrp(g->parts, 0, Part)->seq, "repeat_region", s, e, -1, '.') ;
  putIdAttr (&first, "ID", 0, id, 0) ;
  fprintf (out, ";members=%d", n) ;
  fputc ('\n', out) ;
  for (int j = 0 ; j < n ; ++j)
    { char sub[32] ; snprintf (sub, sizeof(sub), ".%d", j + 1) ;
      char *cid = new (strlen(id) + strlen(sub) + 1, char) ;
      strcpy (cid, id) ; strcat (cid, sub) ;
      writePart (arrp(g->parts, j, Part), cid, 0, id, 0) ;
      newFree (cid, strlen(cid) + 1, char) ;
    }
}

static void groupClear (Group *g)
{
  for (int j = 0 ; j < arrayMax(g->parts) ; ++j)
    { Part *p = arrp(g->parts, j, Part) ; if (p->gaps) arrayDestroy (p->gaps) ; }
  arrayMax (g->parts) = 0 ;
  if (g->id) { newFree (g->id, strlen(g->id)+1, char) ; g->id = 0 ; }
  g->isM = false ; g->nExpect = 0 ; g->tsd = 0 ; g->seq = g->start = g->end = 0 ;
}

static char *gff3Usage =
  "Usage: reptools gff3 [-o <out.gff3>] [-source <name>] <in.1rep>\n"
  "  Writes the annotation of a .1rep file (onerep.h) as GFF3 in its genome coordinates.\n"
  "  An m group of three parts that tile it (LTR, internal, LTR), of an LTR library entry,\n"
  "  is written as repeat_region > target_site_duplication x2 + LTR_retrotransposon >\n"
  "  five_prime_LTR + three_prime_LTR; other matches as one feature each, under a\n"
  "  repeat_region for each other m cluster.\n"
  "  -o <file>       output file [stdout]\n"
  "  -source <name>  GFF3 column 2 [the program in the first provenance line, else 1rep]\n" ;

static int gff3 (int argc, char *argv[])
{
  char *outFile = 0 ;
  while (argc && **argv == '-')
    if (!strcmp (*argv, "-o") && argc > 1) { outFile = argv[1] ; argc -= 2 ; argv += 2 ; }
    else if (!strcmp (*argv, "-source") && argc > 1) { source = argv[1] ; argc -= 2 ; argv += 2 ; }
    else die ("unknown option %s\n%s", *argv, gff3Usage) ;
  if (argc != 1) { fprintf (stderr, "%s", gff3Usage) ; return argc ? 1 : 0 ; }

  OneSchema *schema = oneSchemaCreateFromText (repeatSchemaText) ;
  OneFile *of = oneFileOpenRead (argv[0], schema, "rep", 1) ;
  if (!of) die ("failed to open %s as a .1rep file", argv[0]) ;
  I64 nProv = of->info['!'] ? of->info['!']->accum.count : 0 ;
  if (!source) source = (nProv && of->provenance[0].program) ? of->provenance[0].program : "1rep" ;

  out = outFile ? fopen (outFile, "w") : stdout ;
  if (!out) die ("failed to open %s", outFile) ;

  aSeqName = arrayCreate (64, char*) ;
  aSeqLen  = arrayCreate (64, I64) ;
  aLib     = arrayCreate (64, LibEntry) ;
  Group g = { 0 } ;
  g.parts = arrayCreate (8, Part) ;
  Part *cur = 0 ;            // the part the current M started
  bool headerDone = false ;
  I64 nGroup = 0, nM = 0 ;

  while (oneReadLine (of))
    switch (of->lineType)
      {
      case 'S':     // a sequence of the genome skeleton
	array(aSeqName, arrayMax(aSeqName), char*) = strDup (oneString(of)) ;
	array(aSeqLen, arrayMax(aSeqLen), I64) = 0 ;
	break ;
      case 'C': case 'G':
	if (arrayMax(aSeqLen)) arr(aSeqLen, arrayMax(aSeqLen)-1, I64) += oneInt(of,0) ;
	break ;
      case 'I':     // a library entry
	{ LibEntry *e = arrayp(aLib, arrayMax(aLib), LibEntry) ;
	  e->name = strDup (oneString(of)) ; e->len = oneInt(of,1) ;
	}
	break ;
      case 'Y': if (arrayMax(aLib)) arrp(aLib, arrayMax(aLib)-1, LibEntry)->type = strDup (oneString(of)) ; break ;
      case 'X': if (arrayMax(aLib)) arrp(aLib, arrayMax(aLib)-1, LibEntry)->x = oneInt(of,0) ; break ;
      case 'm': case 'M':
	if (!headerDone)    // the skeleton is complete before the first annotation
	  { fprintf (out, "##gff-version 3\n") ;
	    for (int i = 0 ; i < arrayMax(aSeqName) ; ++i)
	      { fprintf (out, "##sequence-region ") ; putEsc (arr(aSeqName, i, char*)) ;
		fprintf (out, " 1 %lld\n", (long long)arr(aSeqLen, i, I64)) ;
	      }
	    fprintf (out, "# converted from %s by reptools gff3\n", argv[0]) ;
	    for (I64 i = 0 ; i < nProv ; ++i)
	      fprintf (out, "# provenance: %s %s %s\n", of->provenance[i].program,
		       of->provenance[i].version, of->provenance[i].date) ;
	    for (I64 i = 0 ; i < oneReferenceCount(of) ; ++i)
	      fprintf (out, "# reference %lld: %s\n", (long long)of->reference[i].count,
		       of->reference[i].filename) ;
	    headerDone = true ;
	  }
	if (of->lineType == 'm')
	  { writeGroup (&g) ; groupClear (&g) ; ++nGroup ;
	    g.isM = true ; g.nExpect = oneInt(of,0) ;
	    g.seq = oneInt(of,1) ; g.start = oneInt(of,2) ; g.end = oneInt(of,3) ;
	    cur = 0 ;
	  }
	else
	  { I64 seq = oneInt(of,0) ;
	    if (seq < 0 || seq >= arrayMax(aSeqName))
	      die ("M line %lld: sequence index %lld out of range", (long long)of->line, (long long)seq) ;
	    if (!g.isM || arrayMax(g.parts) >= g.nExpect)   // an M outside any m: a group of its own
	      { writeGroup (&g) ; groupClear (&g) ; ++nGroup ; }
	    cur = arrayp(g.parts, arrayMax(g.parts), Part) ;
	    memset (cur, 0, sizeof(Part)) ;
	    cur->seq = seq ; cur->start = oneInt(of,1) ; cur->end = oneInt(of,2) ;
	    cur->B = -1 ; cur->nParse = -1 ;
	    ++nM ;
	  }
	break ;
      case 'i':
	if (g.id) newFree (g.id, strlen(g.id)+1, char) ;
	g.id = strDup (oneString(of)) ;
	break ;
      case 'D': g.tsd = oneInt(of,0) ; break ;   // on the m, or on a lone M
      case 'B': if (cur) cur->B = oneInt(of,0) ; break ;
      case 'L': if (cur) { cur->li = oneInt(of,0) ; cur->la = oneInt(of,1) ; cur->lb = oneInt(of,2) ; } break ;
      case 'R': if (cur) cur->isRC = true ; break ;
      case 'T': if (cur) { cur->tLen = oneInt(of,0) ; cur->tLib = oneInt(of,1) ; } break ;
      case 'P': if (cur) cur->nParse = oneLen(of) ; break ;
      case 'E':
	if (cur)
	  { I64 *x = oneIntList(of), n = oneLen(of) ;
	    cur->gaps = arrayCreate (n, I64) ;
	    for (I64 j = 0 ; j < n ; ++j) array(cur->gaps, j, I64) = x[j] ;
	  }
	break ;
      default: break ;
      }
  writeGroup (&g) ;
  if (!headerDone) fprintf (out, "##gff-version 3\n") ;

  fprintf (stderr, "gff3: %lld groups, %lld M lines ->", (long long)nGroup, (long long)nM) ;
  for (int k = 0 ; featName[k] ; ++k)
    if (nFeat[k]) fprintf (stderr, " %lld %s", (long long)nFeat[k], featName[k]) ;
  fprintf (stderr, "\n") ;

  if (outFile) fclose (out) ;
  groupClear (&g) ; arrayDestroy (g.parts) ;
  oneFileClose (of) ;
  oneSchemaDestroy (schema) ;
  return 0 ;
}

/************ main ************/

static struct { char *name ; char *summary ; } subcommand[] = {
  { "horlib", "mark the multimer (HOR) entries of a satellite .1lib library" },
  { "gff3",   "write the annotation in a .1rep file as GFF3" },
} ;
#define N_SUBCOMMAND (int)(sizeof(subcommand)/sizeof(subcommand[0]))

int main (int argc, char *argv[])
{
  timeUpdate (0) ;
  storeCommandLine (argc, argv) ;
  char *argv0 = argv[0] ;
  --argc ; ++argv ;

  if (!argc)
    { fprintf (stderr, "Usage: reptools <command> [options] <arguments>\n"
	       "  Tools for repeat .1lib library and .1rep annotation files. Give a command with no arguments for its usage.\n"
	       "  Commands:\n") ;
      for (int k = 0 ; k < N_SUBCOMMAND ; ++k) fprintf (stderr, "    %-10s %s\n", subcommand[k].name, subcommand[k].summary) ;
      exit (0) ;
    }

  int result ;
  if (!strcmp (*argv, "horlib")) result = horlib (argc-1, argv+1, argv0) ;
  else if (!strcmp (*argv, "gff3")) result = gff3 (argc-1, argv+1) ;
  else die ("unknown command %s: give no arguments to list the commands", *argv) ;

  fprintf (stderr, "total: ") ; timeTotal (stderr) ;
  return result ;
}

/******************* end of file **************/
