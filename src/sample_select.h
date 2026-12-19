/* sample_select.h — choose which individuals a conversion or extract keeps.
 *
 * A selection is either an include list (--samples / --samples-file) or an
 * exclude list (--exclude-samples), never both. Names are individual ids:
 * the part of a sequence name after its last '^', a BAM's SM tag, or a VCF
 * sample column. Every name given must match some sample, so a typo is an
 * error rather than a silently smaller (or unchanged) data set.
 */
#ifndef BPP_SEQS_SAMPLE_SELECT_H
#define BPP_SEQS_SAMPLE_SELECT_H

#include <stdio.h>

typedef struct {
    char **names;
    int   *hits;        /* per name: times it matched a sample */
    int    n;
    int    exclude;     /* 1: names are dropped; 0: only names are kept */
    int    active;
} SampleSel;

void sample_sel_init(SampleSel *s);
void sample_sel_free(SampleSel *s);

/* Add comma-separated names. `exclude` must agree with earlier additions.
 * Returns 0, or -1 (with a message on stderr) on a mixed include/exclude. */
int  sample_sel_add_list(SampleSel *s, const char *csv, int exclude);

/* Add the first whitespace-delimited token of each line of `path` (blank
 * lines and '#' comments skipped), so an Imap trimmed to the wanted rows
 * works as a samples file. Returns 0, or -1 with a message on stderr. */
int  sample_sel_add_file(SampleSel *s, const char *path, int exclude);

/* Does the selection keep individual `id`? Inactive selections keep all.
 * Records the match so unmatched names can be reported. */
int  sample_sel_keeps(SampleSel *s, const char *id);

/* As sample_sel_keeps(), without recording a match: for deciding which
 * Imap rows to write, which are not samples in the data. */
int  sample_sel_selects(const SampleSel *s, const char *id);

/* Print every selection name that matched no sample. Returns how many. */
int  sample_sel_report_unmatched(const SampleSel *s, FILE *err);

#endif
