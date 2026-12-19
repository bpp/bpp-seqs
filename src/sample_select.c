#define _POSIX_C_SOURCE 200809L

#include "sample_select.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

void sample_sel_init(SampleSel *s) { memset(s, 0, sizeof(*s)); }

void sample_sel_free(SampleSel *s)
{
    for (int i = 0; i < s->n; i++) free(s->names[i]);
    free(s->names);
    free(s->hits);
    sample_sel_init(s);
}

static int set_mode(SampleSel *s, int exclude)
{
    if (s->active && s->exclude != exclude) {
        fprintf(stderr, "Error: --exclude-samples cannot be combined with "
                        "--samples or --samples-file.\n");
        return -1;
    }
    s->active  = 1;
    s->exclude = exclude;
    return 0;
}

static void add_name(SampleSel *s, const char *name, size_t len)
{
    if (len == 0) return;
    for (int i = 0; i < s->n; i++)
        if (strlen(s->names[i]) == len && strncmp(s->names[i], name, len) == 0) return;
    s->names = realloc(s->names, sizeof(char *) * (size_t)(s->n + 1));
    s->hits  = realloc(s->hits,  sizeof(int)    * (size_t)(s->n + 1));
    s->names[s->n] = strndup(name, len);
    s->hits[s->n]  = 0;
    s->n++;
}

int sample_sel_add_list(SampleSel *s, const char *csv, int exclude)
{
    if (set_mode(s, exclude) != 0) return -1;
    const char *p = csv;
    while (*p) {
        size_t len = strcspn(p, ",");
        const char *b = p, *e = p + len;
        while (b < e && isspace((unsigned char)*b)) b++;
        while (e > b && isspace((unsigned char)e[-1])) e--;
        add_name(s, b, (size_t)(e - b));
        p += len;
        if (*p == ',') p++;
    }
    return 0;
}

int sample_sel_add_file(SampleSel *s, const char *path, int exclude)
{
    if (set_mode(s, exclude) != 0) return -1;
    FILE *f = fopen(path, "r");
    if (!f) {
        fprintf(stderr, "Error: cannot open samples file '%s'\n", path);
        return -1;
    }
    char *line = NULL;
    size_t cap = 0;
    int before = s->n;
    while (getline(&line, &cap, f) >= 0) {
        const char *b = line;
        while (isspace((unsigned char)*b)) b++;
        if (*b == '#' || *b == '\0') continue;
        add_name(s, b, strcspn(b, " \t\r\n"));
    }
    free(line);
    fclose(f);
    if (s->n == before) {
        fprintf(stderr, "Error: samples file '%s' names no samples\n", path);
        return -1;
    }
    return 0;
}

static int find(const SampleSel *s, const char *id)
{
    for (int i = 0; i < s->n; i++)
        if (strcmp(s->names[i], id) == 0) return i;
    return -1;
}

int sample_sel_selects(const SampleSel *s, const char *id)
{
    if (!s || !s->active) return 1;
    int i = id ? find(s, id) : -1;
    return s->exclude ? (i < 0) : (i >= 0);
}

int sample_sel_keeps(SampleSel *s, const char *id)
{
    if (!s || !s->active) return 1;
    int i = id ? find(s, id) : -1;
    if (i >= 0) s->hits[i]++;
    return s->exclude ? (i < 0) : (i >= 0);
}

int sample_sel_report_unmatched(const SampleSel *s, FILE *err)
{
    int n = 0;
    if (!s || !s->active) return 0;
    for (int i = 0; i < s->n; i++) {
        if (s->hits[i]) continue;
        n++;
        if (err) fprintf(err, "Error: %s sample '%s' matches no sample in the data.\n",
                         s->exclude ? "excluded" : "selected", s->names[i]);
    }
    return n;
}
