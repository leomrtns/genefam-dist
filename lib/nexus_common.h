/* Copyright (C) 2009-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */

/*! \file nexus_common.h 
 *  \brief File handling functions for nexus format in general.
 */

#ifndef _biomcmc_nexus_common_h_
#define _biomcmc_nexus_common_h_

#include "lowlevel.h"
#include "empirical_frequency.h"

/*! \brief maximum name length for taxa (alignment and tree files). */
#define MAX_NAME_LENGTH 4096 

/*! \brief General function that stores file content into char_vector_struct, removing shell-type comments */
char_vector new_char_vector_from_file (char *filename);
/*! \brief Order the elements of char_vector_struct from longer string to smaller; can be used after calling
 * new_char_vector_from_file() but not on topology-associated char_vectors since other structures may depend on current
 * ordering (like alignment or tree leaves) */
void char_vector_longer_first_order (char_vector vec);

/*! \brief Removes (possible nested/multiline) nexus comments of the form [] (brackets). */
char* remove_nexus_comments (char **string, size_t *stringsize, FILE *stream);
/*! \brief Changes uppercase characters by lowercase versions. */
char* lowercase_string (char *string);
/*! \brief Changes lowercase characters by uppercase versions. */
char* uppercase_string (char *string);
/*! \brief Removes spaces, tabs from string. */
char* remove_space_from_string (char *string);
/*! \brief returns bool::false if string is composed only of space characters (' ', '\n', '\r', '\t', etc). */
bool nonempty_string (char *string);
/*! \brief returns bool::false if first nonspace character of string is ';' (FASTA comment) or '#' (HUPO extension) */
bool nonempty_fasta_line (char *string);

#endif
