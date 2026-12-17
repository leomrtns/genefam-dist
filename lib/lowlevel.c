/* Copyright (C) 2009-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */

/* Shared memory, text input, and assignment helpers for the native library. */

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "lowlevel.h"
#include <curupixa/assignment.h>
#include <errno.h>
#include <limits.h>

/* error-safe memory allocation functions */
void *
biomcmc_malloc (size_t size)
{
  void *value = malloc (size);
  if (value == NULL) biomcmc_error ( "biomcmc_malloc error allocating %d bites", size);
  return value;
}

void *
biomcmc_realloc (void *ptr, size_t size)
{
  void *value = (void *) realloc ((void *)ptr, size);
  if (value == NULL) biomcmc_error ( "biomcmc_realloc error on pointer 0x%08X of %d bites\n", ptr, size);
  return value;
}

FILE *
biomcmc_fopen (const char *path, const char *mode)
{
  FILE *fp = fopen (path, mode);
  if (fp == NULL) {
    fprintf (stderr, "Please check if path is correct, if there are non-ASCII characters in file name,\n");
    fprintf (stderr, "if you have enough permissions (to read/write). Remember that paths are relative to\n");
    fprintf (stderr, "where this program is being called\n");
    biomcmc_error ( "problem opening file \"%s\" with mode \"%s\"", path, mode);
  }
  return fp;
}

void
biomcmc_error (const char *template, ...)
{
  va_list ap;

  fprintf (stderr, "genefam error: ");
  va_start (ap, template);
  vfprintf (stderr, template, ap);
  va_end (ap);
  fprintf (stderr, "\n");
  fprintf (stderr, "[note to developers] If you want to debug, set a breakpoint on function biomcmc_error()\n");
  fflush (stderr);
  exit (EXIT_FAILURE);
}

int
compare_int_increasing (const void *a, const void *b)
{
  return (*(int *) a - *(int *) b);
}

int
compare_int_decreasing (const void *a, const void *b)
{
  return (*(int *) b - *(int *) a);
}

int
compare_double_increasing (const void *a, const void *b)
{
  if ((*(double *) a) > (*(double *) b)) return 1;
  if ((*(double *) a) < (*(double *) b)) return -1;
  return 0;
}

int
compare_double_decreasing (const void *a, const void *b)
{
  if ((*(double *) a) < (*(double *) b)) return 1;
  if ((*(double *) a) > (*(double *) b)) return -1;
  return 0;
}

int
biomcmc_getline (char **lineptr, size_t *n, FILE *stream)
{
  if (!lineptr) biomcmc_error ("NULL pointer sent to biomcmc_getline() as target string");
  if (!n)       biomcmc_error ("string length unavailable to biomcmc_getline()");
  if (!stream)  biomcmc_error ("lack of input file in biomcmc_getline()");

  ssize_t length = getline (lineptr, n, stream);
  if (length < 0 || ferror (stream)) return -1;
  char *line = *lineptr;
  char *carriage_return = memchr (line, '\r', (size_t) length);
  if (carriage_return) {
    /* Treat CR as a line delimiter and leave any later bytes for the next call. */
    ssize_t through_carriage_return = carriage_return - line + 1;
    for (ssize_t i = length; i > through_carriage_return; i--)
      if (ungetc ((unsigned char) line[i - 1], stream) == EOF) return -1;
    carriage_return[0] = '\n';
    carriage_return[1] = '\0';
    length = through_carriage_return;
  }
  if (length > INT_MAX) { errno = EOVERFLOW; return -1; }
  return (int) length;
}

char_vector
new_char_vector (int nstrings)
{
  char_vector vec;
  int i;

  if (nstrings < 1) biomcmc_error ("Vector of strings should have at least one string");

  vec = (char_vector) biomcmc_malloc (sizeof (struct char_vector_struct));
  vec->nstrings = nstrings;
  vec->ref_counter = 1;
  vec->next_avail = 0;

  vec->string = (char**)  biomcmc_malloc (nstrings * sizeof (char*));
  vec->nchars = (size_t*) biomcmc_malloc (nstrings * sizeof (size_t));

  for (i=0; i < nstrings; i++) {
    vec->string[i] = (char*) biomcmc_malloc (sizeof (char));
    vec->string[i][0] = '\0';
    vec->nchars[i] = 0;
  }
  return vec;
}

char_vector
new_char_vector_fixed_length (int nstrings, int nchars)
{
  char_vector vec;
  int i;

  if (nstrings < 1) biomcmc_error ("Vector of strings should have at least one string");

  vec = (char_vector) biomcmc_malloc (sizeof (struct char_vector_struct));
  vec->nstrings = nstrings;
  vec->ref_counter = 1;
  vec->next_avail = 0;

  vec->string = (char**)  biomcmc_malloc (nstrings * sizeof (char*));
  vec->nchars = (size_t*) biomcmc_malloc (nstrings * sizeof (size_t));

  for (i=0; i < nstrings; i++) {
    vec->string[i] = (char*) biomcmc_malloc ((nchars+1) * sizeof (char)); //ending '\0'
    vec->string[i][0] = '\0';
    vec->nchars[i] = (size_t) nchars;
  }
  return vec;
}

void
del_char_vector (char_vector vec)
{
  int i;
  if (!vec) return;
  if (--vec->ref_counter) return;
  if (vec->string) {
    for (i=vec->nstrings-1; i >=0; i--) if (vec->string[i]) free (vec->string[i]);
    free (vec->string);
  }
  if (vec->nchars) free (vec->nchars);
  free (vec);
}

void
char_vector_link_string_at_position (char_vector vec, char *string, int position)
{
  if (position >= vec->nstrings) char_vector_expand_nstrings (vec, position+1);
  if (vec->nchars[position]) free (vec->string[position]);

  vec->nchars[position] = strlen (string); /* Actually alloc'ed memory may be larger than this (next line fix it) */
  string = (char*) biomcmc_realloc ((char*)string, (vec->nchars[position]+1) * sizeof (char));
  vec->string[position] = string;
  
  // TODO: next_avail may be before position; should we assume char_vector is always increasing?
  vec->next_avail = position+1;
}

void
char_vector_add_string_at_position (char_vector vec, char *string, int position)
{
  size_t l;

  string = string + strspn (string, " \t"); /* skip leading spaces */
  l = strlen (string);

  if (!l) return; /* do nothing with empty strings - like last line of some nexus alignments */
  if (position >= vec->nstrings) char_vector_expand_nstrings (vec, position+1);

  if (l > vec->nchars[position]) {
    vec->nchars[position] = l;
    vec->string[position] = (char*) biomcmc_realloc ((char*)vec->string[position], (l+1) * sizeof (char));
  }
  strncpy (vec->string[position], string, l+1); /* l+1 will insert the ending null */
  vec->next_avail = position+1;
}

void
char_vector_add_string (char_vector vec, char *string)
{
  char_vector_add_string_at_position (vec, string, vec->next_avail);
}

void
char_vector_append_string_at_position (char_vector vec, char *string, int position)
{
  size_t l, this_l;
  
  string = string + strspn (string, " \t"); /* skip leading spaces */
  l = strlen (string);

  if (!l) return; /* do nothing with empty strings - like last line of some nexus alignments */
  if (position < 0) position = 0; /* vec->next_avail works for add_string() but not here... */

  if (position >= vec->nstrings) char_vector_expand_nstrings (vec, position+1);
  this_l = strlen (vec->string[position]); /* we assume there is an ending null at vec->string  */

  if ((l+this_l) > vec->nchars[position]) {
    vec->nchars[position] = l + this_l;
    vec->string[position] = (char*) biomcmc_realloc ((char*)vec->string[position], (l + this_l + 1) * sizeof (char));
  }
  strncpy (vec->string[position] + this_l, string, l + 1); /* l+1 will insert the ending null */
}

void
char_vector_append_string (char_vector vec, char *string)
{
  char_vector_append_string_at_position (vec, string, vec->next_avail-1);
}

void
char_vector_expand_nstrings (char_vector vec, int new_size)
{
  int i;

  if (new_size < vec->nstrings) biomcmc_error ("I refuse to reduce char_vector size. This is a bug/feature.");

  vec->string = (char**)  biomcmc_realloc ((char**)  vec->string, new_size * sizeof (char*));
  vec->nchars = (size_t*) biomcmc_realloc ((size_t*) vec->nchars, new_size * sizeof (size_t));

  for (i=vec->nstrings; i < new_size; i++) {
    vec->string[i] = (char*) biomcmc_malloc (sizeof (char));
    vec->string[i][0] = '\0';
    vec->nchars[i] = 0;
  }
  
  vec->nstrings = new_size;
}

void
char_vector_reorder_strings (char_vector vec, int *order)
{
  char  **ptr_c; // tmp pointer to keep track of labels (otherwise once t[2]=t[1] we loose old t[2]...)
  size_t *ptr_i; // tmp pointer to keep track of allocated memory inside char_vector_struct::
  int i;

  if (!vec->next_avail) return; /* if char_vector doesn't have any elements yet */

  ptr_c = (char**)  biomcmc_malloc (vec->nstrings * sizeof (char*));
  ptr_i = (size_t*) biomcmc_malloc (vec->nstrings * sizeof (size_t));

  /* Vector version of tmp = a; a = b; b = tmp; [geek curiosity: how would a "XOR swap" work in this case?] */
  for (i=0; i < vec->nstrings; i++) { 
    ptr_c[i] = vec->string[i]; 
    ptr_i[i] = vec->nchars[i];
  }
  for (i=0; i < vec->nstrings; i++) { 
    vec->string[i] = ptr_c[order[i]]; 
    vec->nchars[i] = ptr_i[order[i]];
  }
  if (ptr_c) free (ptr_c);
  if (ptr_i) free (ptr_i);
}

int
char_vector_remove_empty_strings (char_vector vec)
{
  int i, n_invalid = 0, n_valid=0, *valid;
  size_t length;

  if (!vec->next_avail) return 0; /* if char_vector doesn't have any elements yet */

  /* vector with indexes of valid (non-empty) strings */
  valid = (int*) biomcmc_malloc (vec->nstrings * sizeof (int));
  for (i=0; i < vec->nstrings; i++) { /* find non-empty strings and realloc them */
    length = strlen (vec->string[i]);
    if (!length) { /* empty string - this shouldn't happen and will be reported through the return value */
      n_invalid++;
      if (vec->string[i]) free (vec->string[i]); /* the condition is always true... */
    }
    else { /* valid string */
      valid[n_valid++] = i;
      if (length < vec->nchars[i]) { /* we can save some space, since nchars gives us the allocated memory */
        vec->nchars[i] = length;
        vec->string[i] = (char*) biomcmc_realloc ((char*) vec->string[i], (length+1) * sizeof (char));
      }
    }
  }

  if (!n_invalid) { if (valid) free (valid); return n_invalid; } /* all strings are valid: return zero */

  /* now we can reduce the vector of strings */
  char_vector_reduce_to_valid_strings (vec, valid, n_valid);
  
  if (valid) free (valid);
  return n_invalid;
}

int
char_vector_remove_duplicate_strings (char_vector vec)
{
  int i, j, k, *valid, n_valid = 0;
  bool equal;

  valid = (int*) biomcmc_malloc (vec->nstrings * sizeof (int));

  if (!vec->next_avail) return 0; /* if char_vector doesn't have any elements yet */

  for (i=0; i < vec->nstrings - 1; i++) if (vec->string[i]) {
    valid[n_valid++] = i; /* valid since it is leftmost, and not NULLified before */
    for (j = i + 1; j < vec->nstrings; j++) if ((vec->string[j]) && (vec->nchars[i] == vec->nchars[j])) {
      for (equal = true, k = 0; (equal == true) && (k < (int) vec->nchars[i]); k++) /* scan both strings */
        if (vec->string[i][k] != vec->string[j][k]) equal = false; /* if they are different, do nothing */
      if (equal == true) { /* if they are equal, we free the memory and NULLify superfluous element */
        if (vec->string[j]) free (vec->string[j]); /* the condition is always true... */
        vec->string[j] = NULL;
      }
    }
  }
  if (vec->string[i]) valid[n_valid++] = i; /* check if last string is unique or not (my most common mistake) */

  if (n_valid == vec->nstrings) { if (valid) free (valid); return 0; }

  i = vec->nstrings;
  /* TODO: for alignments (seq AND seqname) we want both, the original and the reduced */
  char_vector_reduce_to_valid_strings (vec, valid, n_valid);

  if (valid) free (valid);
  return (i - n_valid); /* number of chopped elements (= (old vec->nstrings) - (new vec->nstrings) ) */
}

void
char_vector_reduce_to_valid_strings (char_vector vec, int *valid, int n_valid)
{
  int i;

  for (i=0; i < n_valid; i++) {
    vec->string[i] = vec->string[ valid[i] ];
    vec->nchars[i] = vec->nchars[ valid[i] ];
  }
  vec->nstrings = n_valid;

  vec->string = (char**)  biomcmc_realloc ((char**)  vec->string, n_valid * sizeof (char*));
  vec->nchars = (size_t*) biomcmc_realloc ((size_t*) vec->nchars, n_valid * sizeof (size_t));
}  

void
hungarian_reset (hungarian p)
{
  size_t bytes = (size_t) p->size * sizeof (int);
  for (int i = 0; i < p->size; i++) memset (p->cost[i], 0, bytes);
  int *const vectors[] = {p->col_mate, p->row_mate, p->row_dec, p->col_inc,
                         p->unchosen_row, p->parent_row, p->slack_row, p->slack};
  for (size_t i = 0; i < sizeof (vectors) / sizeof (*vectors); i++) memset (vectors[i], 0, bytes);
  p->initial_cost = p->final_cost = 0;
}

hungarian
new_hungarian (int size)
{
  if (size < 0) biomcmc_error ("invalid assignment size");
  size_t capacity = size > 0 ? (size_t) size : 1;
  if (capacity > SIZE_MAX / sizeof (int *) || capacity > SIZE_MAX / sizeof (int))
    biomcmc_error ("assignment size exceeds the allocation range");
  hungarian p = biomcmc_malloc (sizeof (*p));
  p->size = size;
  p->cost = biomcmc_malloc (capacity * sizeof (*p->cost));
  for (int i = 0; i < size; i++) p->cost[i] = biomcmc_malloc (capacity * sizeof (**p->cost));
  int **const vectors[] = {&p->col_mate, &p->row_mate, &p->row_dec, &p->col_inc,
                          &p->unchosen_row, &p->parent_row, &p->slack_row, &p->slack};
  for (size_t i = 0; i < sizeof (vectors) / sizeof (*vectors); i++)
    *vectors[i] = biomcmc_malloc (capacity * sizeof (int));
  hungarian_reset (p);
  return p;
}

void
hungarian_update_cost (hungarian p, int row, int col, int cost)
{
  if (row >= 0 && row < p->size && col >= 0 && col < p->size) p->cost[row][col] = cost;
}

void
del_hungarian (hungarian p)
{
  if (!p) return;
  for (int i = 0; i < p->size; i++) free (p->cost[i]);
  void *const buffers[] = {p->cost, p->col_mate, p->row_mate, p->row_dec, p->col_inc,
                          p->unchosen_row, p->parent_row, p->slack_row, p->slack};
  for (size_t i = 0; i < sizeof (buffers) / sizeof (*buffers); i++) free (buffers[i]);
  free (p);
}

/* Row minima give a lower bound on the assignment cost. The historical greedy
 * order is already optimal whenever it can assign each row its minimum. */
static bool
match_row_minima (const double *costs, size_t size, hungarian p, size_t *matches, double *total)
{
  *total = 0.;
  bool complete = true;
  for (size_t column = 0; column < size; column++) p->row_mate[column] = -1;
  for (size_t row = 0; row < size; row++) {
    const double *choices = costs + row * size;
    double minimum = choices[0];
    for (size_t column = 1; column < size; column++)
      if (choices[column] < minimum) minimum = choices[column];
    size_t column = 0;
    while (column < size && (choices[column] != minimum || p->row_mate[column] >= 0)) column++;
    if (column == size || minimum > INT_MAX) {
      matches[row] = SIZE_MAX;
      complete = false;
      continue;
    }
    p->row_mate[column] = (int) row;
    p->row_dec[row] = (int) minimum;
    matches[row] = column;
    *total += minimum;
  }
  for (size_t column = 0; column < size; column++) p->col_inc[column] = 0;
  return complete;
}

/* Every perfect matching among zero reduced costs has the same optimum.
 * Start with the still-feasible greedy choices, then visit rows and columns
 * in legacy order to choose a completion among those equal-cost optima. */
static bool
complete_optimal_match (const double *reduced, size_t size, hungarian p, size_t *matches)
{
  for (size_t column = 0; column < size; column++) p->row_mate[column] = -1;
  for (size_t row = 0; row < size; row++) {
    int preferred = p->slack_row[row];
    matches[row] = SIZE_MAX;
    if (preferred >= 0 && reduced[row * size + (size_t) preferred] == 0.) {
      matches[row] = (size_t) preferred;
      p->row_mate[preferred] = (int) row;
    }
  }
  for (;;) {
    size_t pending = 0;
    for (size_t i = 0; i < size; i++) {
      p->parent_row[i] = -1;
      p->slack[i] = matches[i] == SIZE_MAX;
      if (p->slack[i]) p->unchosen_row[pending++] = (int) i;
    }
    if (!pending) return true;
    size_t sink = SIZE_MAX;
    for (size_t next = 0; next < pending && sink == SIZE_MAX; next++) {
      int row = p->unchosen_row[next];
      for (size_t column = 0; column < size; column++) {
        if (p->parent_row[column] >= 0 || reduced[(size_t) row * size + column] != 0.) continue;
        p->parent_row[column] = row;
        int matched = p->row_mate[column];
        if (matched < 0) { sink = column; break; }
        if (!p->slack[matched]) {
          p->slack[matched] = 1;
          p->unchosen_row[pending++] = matched;
        }
      }
    }
    if (sink == SIZE_MAX) return false;
    while (sink != SIZE_MAX) {
      int row = p->parent_row[sink];
      size_t previous = matches[row];
      matches[row] = sink;
      p->row_mate[sink] = row;
      sink = previous;
    }
  }
}

void
hungarian_solve (hungarian p, int this_size)
{
  p->initial_cost = 0;
  p->final_cost = -1;
  if (this_size < 0 || this_size > p->size) return;
  if (this_size == 0) { p->final_cost = 0; return; }
  size_t size = (size_t) this_size;
  if (size > SIZE_MAX / size / sizeof (double) || size > SIZE_MAX / sizeof (size_t)) return;
  double *costs = malloc (size * size * sizeof (*costs));
  size_t *matches = malloc (size * sizeof (*matches));
  crpx_assignment_workspace *workspace = NULL;
  if (!costs || !matches) goto done;

  int64_t baseline = 0;
  for (size_t column = 0; column < size; column++) {
    int minimum = p->cost[0][column];
    for (size_t row = 1; row < size; row++)
      if (p->cost[row][column] < minimum) minimum = p->cost[row][column];
    baseline += minimum;
    for (size_t row = 0; row < size; row++)
      costs[row * size + column] = (double) p->cost[row][column] - minimum;
  }
  if (baseline < INT_MIN || baseline > INT_MAX) goto done;

  double total;
  if (!match_row_minima (costs, size, p, matches, &total)) {
    for (size_t i = 0; i < size; i++)
      p->slack_row[i] = matches[i] == SIZE_MAX ? -1 : (int) matches[i];
    if (crpx_assignment_workspace_new (size, size, &workspace) != CRPX_OK ||
        crpx_assignment_jv_with_workspace (workspace, costs, size, size, matches, &total) != CRPX_OK)
      goto done;
    for (size_t i = 0; i < size; i++) {
      long double row = workspace->row_potential[i], column = -workspace->column_potential[i];
      if (row < INT_MIN || row > INT_MAX || column < INT_MIN || column > INT_MAX) goto done;
      p->row_dec[i] = (int) row;
      p->col_inc[i] = (int) column;
    }
  }
  if (total < 0. || total > INT_MAX || baseline + total > INT_MAX) goto done;

  for (size_t row = 0; row < size; row++) for (size_t column = 0; column < size; column++) {
    double reduced = costs[row * size + column] - p->row_dec[row] + p->col_inc[column];
    if (reduced < 0. || reduced > INT_MAX) goto done;
    costs[row * size + column] = reduced;
  }
  if (workspace && !complete_optimal_match (costs, size, p, matches))
    memcpy (matches, workspace->row_column, size * sizeof (*matches));
  for (size_t row = 0; row < size; row++) {
    p->col_mate[row] = (int) matches[row];
    p->row_mate[matches[row]] = (int) row;
    for (size_t column = 0; column < size; column++) p->cost[row][column] = (int) costs[row * size + column];
  }
  p->initial_cost = (int) baseline;
  p->final_cost = (int) total;
done:
  crpx_assignment_workspace_free (workspace);
  free (matches);
  free (costs);
}
