/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */

#include <Python.h>
#include <stdlib.h>

#include "curupixa_bridge.h"
#include "genefam_dist.h"
#include "newick_validation.h"

typedef struct {
  PyObject_HEAD
  crpx_global_t runtime;
  PyObject *logger;
  uint8_t level;
} ContextObject;

typedef struct {
  PyObject_HEAD
  topology_space space;
  ContextObject *context;
  uint64_t revision;
  int rooted;
} TreeSpaceObject;

typedef struct {
  PyObject *error;
  PyTypeObject *tree_space_type;
  PyTypeObject *context_type;
  crpx_global_t warnings;
} TreesignalcState;

static struct PyModuleDef treesignalcmodule;
static const char *const log_levels[] = {"fatal", "error", "warning", "info", "verbose", "debug"};

static int
Context_init (ContextObject *self, PyObject *args, PyObject *kwargs)
{
  static char *keywords[] = {"level", "log_file", "logger", NULL};
  const char *name = "warning";
  PyObject *path = Py_None, *logger = Py_None, *encoded = NULL;
  uint8_t level = CRPX_LOGLEVEL_FATAL;
  if (!PyArg_ParseTupleAndKeywords (args, kwargs, "|sOO:Context", keywords, &name, &path, &logger)) return -1;
  while (level <= CRPX_LOGLEVEL_DEBUG && strcmp (name, log_levels[level])) level++;
  if (level > CRPX_LOGLEVEL_DEBUG) {
    PyErr_SetString (PyExc_ValueError, "level must be fatal, error, warning, info, verbose or debug");
    return -1;
  }
  if (logger != Py_None && !PyCallable_Check (logger)) {
    PyErr_SetString (PyExc_TypeError, "logger must be callable or None");
    return -1;
  }
  if (path != Py_None && !PyUnicode_FSConverter (path, &encoded)) return -1;
  crpx_global_t runtime = crpx_global_init (1, "fatal");
  if (!runtime) { Py_XDECREF (encoded); PyErr_NoMemory (); return -1; }
  if (encoded) {
    crpx_logger_set_file (runtime, PyBytes_AS_STRING (encoded), name);
    Py_DECREF (encoded);
    if (!runtime->logfile) {
      crpx_global_finalise (runtime);
      PyErr_SetString (PyExc_OSError, "Curupixá could not open the log file");
      return -1;
    }
  }
  if (logger == Py_None && path == Py_None) crpx_logger_set_level (runtime, level);
  crpx_global_finalise (self->runtime);
  self->runtime = runtime;
  self->level = level;
  Py_XSETREF (self->logger, logger == Py_None ? NULL : Py_NewRef (logger));
  return 0;
}

static int
Context_traverse (ContextObject *self, visitproc visit, void *arg)
{
  Py_VISIT (Py_TYPE (self));
  Py_VISIT (self->logger);
  return 0;
}

static int
Context_clear (ContextObject *self)
{
  Py_CLEAR (self->logger);
  return 0;
}

static void
Context_dealloc (ContextObject *self)
{
  PyTypeObject *type = Py_TYPE (self);
  PyObject_GC_UnTrack (self);
  Context_clear (self);
  crpx_global_finalise (self->runtime);
  type->tp_free ((PyObject *) self);
  Py_DECREF (type);
}

static PyType_Slot Context_slots[] = {
  {Py_tp_doc, "Context(level='warning', log_file=None, logger=None)\n--\n\nAn independent Curupixá diagnostic context."},
  {Py_tp_new, PyType_GenericNew},
  {Py_tp_init, Context_init},
  {Py_tp_dealloc, Context_dealloc},
  {Py_tp_traverse, Context_traverse},
  {Py_tp_clear, Context_clear},
  {0, NULL}
};

static PyType_Spec Context_spec = {
  "treesignal._treesignalc.Context", sizeof (ContextObject), 0,
  Py_TPFLAGS_DEFAULT | Py_TPFLAGS_HAVE_GC, Context_slots
};

static int
select_context (TreesignalcState *state, PyObject *requested, ContextObject *fallback, ContextObject **context)
{
  *context = fallback;
  if (requested != Py_None) {
    if (!PyObject_TypeCheck (requested, state->context_type) || !((ContextObject *) requested)->runtime) {
      PyErr_SetString (PyExc_TypeError, "context must be an initialized treesignal.Context or None");
      return 0;
    }
    *context = (ContextObject *) requested;
  }
  return 1;
}

static void
report_message (TreesignalcState *state, ContextObject *context, uint8_t level, const char *message)
{
  if (!context) {
    if (level == CRPX_LOGLEVEL_WARN) crpx_logger_warning (state->warnings, "%s", message);
    return;
  }
  if (level > context->level) return;
  crpx_logger_message (level, __FILE__, __LINE__, context->runtime, "%s", message);
  PyObject *callback = Py_XNewRef (context->logger);
  if (!callback) return;
  PyObject *type, *value, *traceback;
  PyErr_Fetch (&type, &value, &traceback);
  PyObject *result = PyObject_CallFunction (callback, "ss", log_levels[level], message);
  if (!result) PyErr_WriteUnraisable (callback);
  Py_XDECREF (result);
  Py_DECREF (callback);
  PyErr_Restore (type, value, traceback);
}

static void
report_error (TreesignalcState *state, ContextObject *context)
{
  if (!context || context->level < CRPX_LOGLEVEL_ERROR || !PyErr_Occurred ()) return;
  Py_INCREF (context);
  PyObject *type, *value, *traceback;
  PyErr_Fetch (&type, &value, &traceback);
  PyObject *text = value ? PyObject_Str (value) : NULL;
  const char *message = text ? PyUnicode_AsUTF8 (text) : NULL;
  if (!message) PyErr_Clear ();
  report_message (state, context, CRPX_LOGLEVEL_ERROR, message ? message : "tree operation failed");
  Py_XDECREF (text);
  PyErr_Restore (type, value, traceback);
  Py_DECREF (context);
}

static TreesignalcState *
tree_space_state (TreeSpaceObject *self)
{
  PyObject *module = PyType_GetModuleByDef (Py_TYPE (self), &treesignalcmodule);
  return module ? PyModule_GetState (module) : NULL;
}

static PyObject *
distance_vector_to_tuple (TreesignalcState *state, double *values, int length)
{
  PyObject *item, *result;
  int i;

  if (length < 1) {
    if (values) free (values);
    PyErr_SetString (state->error, "gene and species trees cannot be compared");
    return NULL;
  }
  result = PyTuple_New (length);
  if (!result) {
    free (values);
    return NULL;
  }
  for (i = 0; i < length; i++) {
    item = PyFloat_FromDouble (values[i]);
    if (!item) {
      free (values);
      Py_DECREF (result);
      return NULL;
    }
    PyTuple_SET_ITEM (result, i, item);
  }
  free (values);
  return result;
}

static PyObject *
TreeSpace_new (PyTypeObject *type, PyObject *args, PyObject *kwargs)
{
  TreeSpaceObject *self = (TreeSpaceObject*) type->tp_alloc (type, 0);
  if (self) {
    self->space = NULL;
    self->context = NULL;
    self->rooted = 0;
  }
  return (PyObject*) self;
}

static int
TreeSpace_init (TreeSpaceObject *self, PyObject *args, PyObject *kwargs)
{
  static char *keywords[] = {"newick", "rooted", "context", NULL};
  const char *newick;
  int rooted = 0;
  topology_space parsed;
  PyObject *requested = NULL;
  ContextObject *context = self->context;
  TreesignalcState *state = tree_space_state (self);
  if (!state) return -1;

  if (!PyArg_ParseTupleAndKeywords (args, kwargs, "s|p$O:TreeSpace", keywords, &newick, &rooted, &requested)) return -1;
  if (requested && !select_context (state, requested, NULL, &context)) return -1;
  if (!validate_newick_input (newick)) { report_error (state, context); return -1; }
  parsed = genefam_module_parse_newick_trees (newick, rooted != 0);
  if (!parsed) {
    PyErr_SetString (state->error, "could not parse the Newick tree data");
    report_error (state, context);
    return -1;
  }
  if (self->space) del_topology_space (self->space);
  self->space = parsed;
  self->rooted = rooted;
  self->revision++;
  Py_XSETREF (self->context, (ContextObject *) Py_XNewRef ((PyObject *) context));
  report_message (state, context, CRPX_LOGLEVEL_DEBUG, "Parsed Newick tree space");
  return 0;
}

static int
TreeSpace_traverse (TreeSpaceObject *self, visitproc visit, void *arg)
{
  Py_VISIT (Py_TYPE (self));
  Py_VISIT (self->context);
  return 0;
}

static int
TreeSpace_clear (TreeSpaceObject *self)
{
  Py_CLEAR (self->context);
  return 0;
}

static void
TreeSpace_dealloc (TreeSpaceObject *self)
{
  PyTypeObject *type = Py_TYPE (self);
  PyObject_GC_UnTrack (self);
  TreeSpace_clear (self);
  if (self->space) del_topology_space (self->space);
  type->tp_free ((PyObject *) self);
  Py_DECREF (type);
}

static PyObject *
TreeSpace_repr (TreeSpaceObject *self)
{
  if (!self->space) return PyUnicode_FromString ("<treesignal._treesignalc.TreeSpace (uninitialized)>");
  return PyUnicode_FromFormat (
      "<treesignal._treesignalc.TreeSpace trees=%d distinct=%d rooted=%s>",
      self->space->ntrees,
      self->space->ndistinct,
      self->rooted ? "True" : "False");
}

static PyObject *
TreeSpace_get_ntrees (TreeSpaceObject *self, void *closure)
{
  if (!self->space) return PyLong_FromLong (0);
  return PyLong_FromLong (self->space->ntrees);
}

static PyObject *
TreeSpace_get_ndistinct (TreeSpaceObject *self, void *closure)
{
  if (!self->space) return PyLong_FromLong (0);
  return PyLong_FromLong (self->space->ndistinct);
}

static PyObject *
TreeSpace_get_rooted (TreeSpaceObject *self, void *closure)
{
  return PyBool_FromLong (self->rooted);
}

static PyObject *
TreeSpace_get_context (TreeSpaceObject *self, void *closure)
{
  return Py_NewRef (self->context ? (PyObject *) self->context : Py_None);
}

static PyObject *
TreeSpace_get_taxa (TreeSpaceObject *self, void *closure)
{
  PyObject *result, *label;
  int i, n = self->space ? self->space->taxlabel->nstrings : 0;
  uint64_t revision = self->revision;
  result = PyTuple_New (n);
  if (!result) return NULL;
  if (revision != self->revision) {
    Py_DECREF (result);
    PyErr_SetString (PyExc_RuntimeError, "TreeSpace changed while reading taxa");
    return NULL;
  }
  for (i = 0; i < n; i++) {
    label = PyUnicode_FromString (self->space->taxlabel->string[i]);
    if (!label) { Py_DECREF (result); return NULL; }
    PyTuple_SET_ITEM (result, i, label);
  }
  return result;
}

static PyObject *
TreeSpace_get_has_branch_lengths (TreeSpaceObject *self, void *closure)
{
  int i;
  if (!self->space) Py_RETURN_FALSE;
  for (i = 0; i < self->space->ndistinct; i++) if (!self->space->distinct[i]->blength) Py_RETURN_FALSE;
  Py_RETURN_TRUE;
}

/* Python owns these temporary strings. Avoid the fixed-size sprintf buffers in
 * the historical C serializer, and retain full double precision for lengths. */
static PyObject *
node_to_newick (topology tree, topol_node node)
{
  PyObject *left, *right, *base, *result;
  char length[40];
  if (node->internal) {
    left = node_to_newick (tree, node->left);
    if (!left) return NULL;
    right = node_to_newick (tree, node->right);
    if (!right) { Py_DECREF (left); return NULL; }
    base = PyUnicode_FromFormat ("(%U,%U)", left, right);
    Py_DECREF (left); Py_DECREF (right);
  }
  else base = PyUnicode_FromString (tree->taxlabel->string[node->id]);
  if (!base || !tree->blength || node == tree->root) return base;
  snprintf (length, sizeof (length), "%.17g", tree->blength[node->id]);
  result = PyUnicode_FromFormat ("%U:%s", base, length);
  Py_DECREF (base);
  return result;
}

static PyObject *
TreeSpace_get_newick (TreeSpaceObject *self, void *closure)
{
  PyObject *list, *item, *tree, *separator, *result;
  int i;
  if (!self->space) return PyUnicode_FromString ("");
  uint64_t revision = self->revision;
  list = PyList_New (self->space->ndistinct);
  if (!list) return NULL;
  if (revision != self->revision) {
    Py_DECREF (list);
    PyErr_SetString (PyExc_RuntimeError, "TreeSpace changed while reading Newick");
    return NULL;
  }
  for (i = 0; i < self->space->ndistinct; i++) {
    tree = node_to_newick (self->space->distinct[i], self->space->distinct[i]->root);
    if (!tree) { Py_DECREF (list); return NULL; }
    item = PyUnicode_FromFormat ("%U;", tree);
    Py_DECREF (tree);
    if (!item) { Py_DECREF (list); return NULL; }
    PyList_SET_ITEM (list, i, item);
  }
  separator = PyUnicode_FromString ("\n");
  if (!separator) { Py_DECREF (list); return NULL; }
  result = PyUnicode_Join (separator, list);
  Py_DECREF (separator); Py_DECREF (list);
  return result;
}

static PyObject *
TreeSpace_patristic_matrix (TreeSpaceObject *self, PyObject *args, PyObject *kwargs)
{
  static char *keywords[] = {"index", "context", NULL};
  int index = 0;
  double *dist = NULL;
  topology tree;
  crpx_status status;
  PyObject *result, *requested = Py_None;
  ContextObject *context;
  TreesignalcState *state = tree_space_state (self);
  if (!state) return NULL;
  if (!PyArg_ParseTupleAndKeywords (args, kwargs, "|i$O:patristic_matrix", keywords, &index, &requested) ||
      !select_context (state, requested, self->context, &context)) return NULL;
  if (!self->space || index < 0 || index >= self->space->ndistinct) {
    PyErr_SetString (PyExc_IndexError, "tree index out of range");
    report_error (state, context);
    return NULL;
  }
  tree = self->space->distinct[index];
  int leaves = tree->nleaves;
  status = genefam_topology_patristic_matrix (tree, &dist);
  if (status != CRPX_OK) {
    free (dist);
    if (status == CRPX_ERROR_ALLOCATION) PyErr_NoMemory ();
    else if (status == CRPX_ERROR_NOT_FOUND)
      PyErr_SetString (PyExc_ValueError, "patristic distances require complete branch lengths");
    else if (status == CRPX_ERROR_OVERFLOW || status == CRPX_ERROR_NUMERIC)
      PyErr_SetString (PyExc_ValueError, "patristic distances exceed the finite numeric range");
    else PyErr_Format (PyExc_ValueError, "could not calculate patristic distances: %s", crpx_status_string (status));
    report_error (state, context);
    return NULL;
  }
  Py_XINCREF (context);
  result = PyTuple_New (leaves);
  if (!result) goto done_matrix;
  for (int i = 0; i < leaves; i++) {
    PyObject *row = PyTuple_New (leaves);
    if (!row) { Py_CLEAR (result); goto done_matrix; }
    PyTuple_SET_ITEM (result, i, row);
    for (int j = 0; j < leaves; j++) {
      PyObject *value = PyFloat_FromDouble (dist[(size_t) i * leaves + j]);
      if (!value) { Py_CLEAR (result); goto done_matrix; }
      PyTuple_SET_ITEM (row, j, value);
    }
  }
done_matrix:
  free (dist);
  if (result) report_message (state, context, CRPX_LOGLEVEL_INFO, "Calculated patristic matrix");
  else report_error (state, context);
  Py_XDECREF (context);
  return result;
}

static PyMethodDef TreeSpace_methods[] = {
  {"patristic_matrix", (PyCFunction) TreeSpace_patristic_matrix, METH_VARARGS | METH_KEYWORDS,
   "Return the raw patristic matrix in taxa order for the selected reference."},
  {NULL, NULL, 0, NULL}
};

static PyGetSetDef TreeSpace_getset[] = {
  {"ntrees", (getter) TreeSpace_get_ntrees, NULL, "Number of input trees.", NULL},
  {"ndistinct", (getter) TreeSpace_get_ndistinct, NULL, "Number of retained trees (lengthless topologies are deduplicated).", NULL},
  {"rooted", (getter) TreeSpace_get_rooted, NULL, "Whether root location distinguishes topologies.", NULL},
  {"context", (getter) TreeSpace_get_context, NULL, "Optional diagnostic context.", NULL},
  {"taxa", (getter) TreeSpace_get_taxa, NULL, "Leaf labels in native matrix order.", NULL},
  {"has_branch_lengths", (getter) TreeSpace_get_has_branch_lengths, NULL, "Whether every retained tree has lengths.", NULL},
  {"newick", (getter) TreeSpace_get_newick, NULL, "Retained trees serialized with their raw lengths.", NULL},
  {NULL, NULL, NULL, NULL, NULL}
};

PyDoc_STRVAR (
    TreeSpace_doc,
    "TreeSpace(newick, rooted=False, *, context=None)\n--\n\n"
    "Owning native representation of one or more trees. Distance functions use "
    "the first gene tree and all retained species trees. Length-bearing trees "
    "retain input order; only lengthless topologies are deduplicated.\n\n"
    "Newick data is parsed once during construction. The underlying C topology_space "
    "is retained until this Python object is destroyed, so object-based distance "
    "functions avoid repeated string serialization and parsing.");

static PyType_Slot TreeSpace_slots[] = {
  {Py_tp_dealloc, TreeSpace_dealloc},
  {Py_tp_repr, TreeSpace_repr},
  {Py_tp_doc, (void *) TreeSpace_doc},
  {Py_tp_getset, TreeSpace_getset},
  {Py_tp_methods, TreeSpace_methods},
  {Py_tp_init, TreeSpace_init},
  {Py_tp_new, TreeSpace_new},
  {Py_tp_traverse, TreeSpace_traverse},
  {Py_tp_clear, TreeSpace_clear},
  {0, NULL}
};

static PyType_Spec TreeSpace_spec = {
  "treesignal._treesignalc.TreeSpace", sizeof (TreeSpaceObject), 0,
  Py_TPFLAGS_DEFAULT | Py_TPFLAGS_BASETYPE | Py_TPFLAGS_HAVE_GC, TreeSpace_slots
};

static int
check_legacy_mapping (topology_space gene, topology_space species)
{
  int i, j;
  for (i = 0; i < gene->taxlabel->nstrings; i++) {
    for (j = 0; j < species->taxlabel->nstrings; j++)
      if (strcasestr (gene->taxlabel->string[i], species->taxlabel->string[j])) break;
    if (j == species->taxlabel->nstrings) {
      PyErr_Format (PyExc_ValueError, "gene leaf %s does not contain a reference species label", gene->taxlabel->string[i]);
      return 0;
    }
  }
  return 1;
}

typedef enum { TOPOLOGY_RAW, TOPOLOGY_RESCALED, TOPOLOGY_PVALUE } TopologyComparison;

static PyObject *
compare_topology (TreesignalcState *state, topology_space gene, topology_space species,
                  TopologyComparison mode, int replicates, ContextObject *context)
{
  double *values = NULL;
  int length = 0;
  bool comparable = false;
  if (!check_legacy_mapping (gene, species)) { report_error (state, context); return NULL; }
  crpx_status status = mode == TOPOLOGY_PVALUE
    ? genefam_compare_topology_spaces_pvalue (gene, species, replicates, &values, &length, &comparable)
    : genefam_compare_topology_spaces (gene, species, mode == TOPOLOGY_RESCALED, &values, &length, &comparable);
  if (status != CRPX_OK) {
    free (values);
    if (status == CRPX_ERROR_ALLOCATION) PyErr_NoMemory ();
    else PyErr_Format (state->error, "could not calculate topology distances: %s", crpx_status_string (status));
    report_error (state, context);
    return NULL;
  }
  PyObject *result = distance_vector_to_tuple (state, values, length);
  if (!result) report_error (state, context);
  else if (!comparable)
    report_message (state, context, CRPX_LOGLEVEL_WARN,
                    "Insufficient species or usable splits for topology distances; returning -1 scores");
  else report_message (state, context, CRPX_LOGLEVEL_INFO, "Calculated topology distances");
  return result;
}

static PyObject *
compare_topology_objects (PyObject *module, PyObject *args, PyObject *kwargs, TopologyComparison mode)
{
  static char *keywords[] = {"gene", "species", "context", NULL};
  static char *sample_keywords[] = {"gene", "species", "n_replicates", "context", NULL};
  TreesignalcState *state = PyModule_GetState (module);
  TreeSpaceObject *gene, *species;
  ContextObject *context;
  PyObject *requested = Py_None;
  int replicates = 1000;
  if (mode == TOPOLOGY_PVALUE) {
    if (!PyArg_ParseTupleAndKeywords (args, kwargs, "O!O!|i$O:from_tree_spaces_pvalue", sample_keywords,
                                      state->tree_space_type, &gene, state->tree_space_type, &species,
                                      &replicates, &requested)) return NULL;
    if (replicates < 10) replicates = 10;
  } else if (!PyArg_ParseTupleAndKeywords (args, kwargs, "O!O!|$O:from_tree_spaces", keywords,
                                          state->tree_space_type, &gene, state->tree_space_type, &species,
                                          &requested)) return NULL;
  if (!select_context (state, requested, species->context ? species->context : gene->context, &context)) return NULL;
  if (!gene->space || !species->space) {
    PyErr_SetString (state->error, "received an uninitialized TreeSpace");
    report_error (state, context);
    return NULL;
  }
  Py_XINCREF (context);
  PyObject *result = compare_topology (state, gene->space, species->space, mode, replicates, context);
  Py_XDECREF (context);
  return result;
}

static PyObject *
treesignalc_from_tree_spaces (PyObject *module, PyObject *args, PyObject *kwargs)
{
  return compare_topology_objects (module, args, kwargs, TOPOLOGY_RAW);
}

static PyObject *
treesignalc_from_tree_spaces_rescale (PyObject *module, PyObject *args, PyObject *kwargs)
{
  return compare_topology_objects (module, args, kwargs, TOPOLOGY_RESCALED);
}

static PyObject *
treesignalc_from_tree_spaces_pvalue (PyObject *module, PyObject *args, PyObject *kwargs)
{
  return compare_topology_objects (module, args, kwargs, TOPOLOGY_PVALUE);
}

static PyObject *
compare_topology_strings (PyObject *module, PyObject *args, PyObject *kwargs, TopologyComparison mode)
{
  static char *keywords[] = {"gene_newick", "species_newick", "context", NULL};
  static char *sample_keywords[] = {"gene_newick", "species_newick", "n_replicates", "context", NULL};
  TreesignalcState *state = PyModule_GetState (module);
  const char *gene, *species;
  ContextObject *context;
  PyObject *requested = Py_None;
  int replicates = 1000;
  if (mode == TOPOLOGY_PVALUE) {
    if (!PyArg_ParseTupleAndKeywords (args, kwargs, "ss|i$O:fromtrees_pvalue", sample_keywords,
                                      &gene, &species, &replicates, &requested)) return NULL;
    if (replicates < 10) replicates = 10;
  } else if (!PyArg_ParseTupleAndKeywords (args, kwargs, "ss|$O:fromtrees", keywords,
                                          &gene, &species, &requested)) return NULL;
  if (!select_context (state, requested, NULL, &context)) return NULL;
  if (!validate_newick_input (gene) || !validate_newick_input (species)) {
    report_error (state, context);
    return NULL;
  }
  topology_space gene_space = genefam_module_parse_newick_trees (gene, false);
  topology_space species_space = genefam_module_parse_newick_trees (species, true);
  PyObject *result = NULL;
  if (gene_space && species_space)
    result = compare_topology (state, gene_space, species_space, mode, replicates, context);
  else {
    PyErr_SetString (state->error, "could not parse the Newick tree data");
    report_error (state, context);
  }
  if (gene_space) del_topology_space (gene_space);
  if (species_space) del_topology_space (species_space);
  return result;
}

static PyObject *
treesignalc_fromtrees_string (PyObject *module, PyObject *args, PyObject *kwargs)
{
  return compare_topology_strings (module, args, kwargs, TOPOLOGY_RAW);
}

static PyObject *
treesignalc_fromtrees_rescale_string (PyObject *module, PyObject *args, PyObject *kwargs)
{
  return compare_topology_strings (module, args, kwargs, TOPOLOGY_RESCALED);
}

static PyObject *
treesignalc_fromtrees_pvalue_string (PyObject *module, PyObject *args, PyObject *kwargs)
{
  return compare_topology_strings (module, args, kwargs, TOPOLOGY_PVALUE);
}

static int *
parse_copy_mapping (PyObject *mapping, int n_gene, int n_species)
{
  PyObject *sequence = PySequence_Tuple (mapping);
  if (!sequence) return NULL;
  if (PyTuple_GET_SIZE (sequence) != n_gene) {
    Py_DECREF (sequence);
    PyErr_SetString (PyExc_ValueError, "copy_mapping must give a species index for every gene tip");
    return NULL;
  }
  int *indices = PyMem_New (int, n_gene);
  if (!indices) { Py_DECREF (sequence); PyErr_NoMemory (); return NULL; }
  for (int i = 0; i < n_gene; i++) {
    long index = PyLong_AsLong (PyTuple_GET_ITEM (sequence, i));
    if (PyErr_Occurred () || index < -1 || index >= n_species) {
      PyMem_Free (indices);
      Py_DECREF (sequence);
      if (!PyErr_Occurred ()) PyErr_SetString (PyExc_ValueError, "copy_mapping species index out of range");
      return NULL;
    }
    indices[i] = (int) index;
  }
  Py_DECREF (sequence);
  return indices;
}

static PyObject *
treesignalc_from_tree_spaces_lengths (PyObject *module, PyObject *args, PyObject *kwargs)
{
  static char *keywords[] = {"gene", "species", "normalize", "copy_mapping", "context", NULL};
  TreesignalcState *state = PyModule_GetState (module);
  TreeSpaceObject *gene, *species;
  PyObject *mapping = Py_None, *requested = Py_None;
  ContextObject *context;
  int normalize = 0, length = 0, *indices = NULL;
  double *values = NULL;
  if (!PyArg_ParseTupleAndKeywords (args, kwargs, "O!O!|p$OO:from_tree_spaces_lengths", keywords,
                                    state->tree_space_type, &gene, state->tree_space_type, &species,
                                    &normalize, &mapping, &requested)) return NULL;
  if (!select_context (state, requested, species->context ? species->context : gene->context, &context)) return NULL;
  Py_XINCREF (context);
  if (!gene->space || !species->space) {
    PyErr_SetString (PyExc_ValueError, "received an uninitialized TreeSpace");
    goto failure;
  }
  if (mapping != Py_None) {
    uint64_t gene_revision = gene->revision, species_revision = species->revision;
    indices = parse_copy_mapping (mapping, gene->space->taxlabel->nstrings, species->space->taxlabel->nstrings);
    if (!indices) goto failure;
    if (gene_revision != gene->revision || species_revision != species->revision) {
      PyMem_Free (indices);
      PyErr_SetString (PyExc_ValueError, "TreeSpace changed while reading copy_mapping");
      goto failure;
    }
  }
  crpx_status status = genefam_compare_length_spaces (gene->space, species->space, indices,
                                                     normalize != 0, &values, &length);
  PyMem_Free (indices);
  if (status != CRPX_OK) {
    if (status == CRPX_ERROR_ALLOCATION) PyErr_NoMemory ();
    else if (status == CRPX_ERROR_INVALID_ARGUMENT || status == CRPX_ERROR_NOT_FOUND)
      PyErr_SetString (PyExc_ValueError, mapping == Py_None
        ? "length distances require complete branch lengths and at least two common leaf labels"
        : "copy expansion requires complete branch lengths and at least two shared species");
    else if (status == CRPX_ERROR_OVERFLOW || status == CRPX_ERROR_NUMERIC)
      PyErr_SetString (PyExc_ValueError, "derived branch-length distances exceed the finite numeric range");
    else PyErr_Format (state->error, "could not calculate length distances: %s", crpx_status_string (status));
    goto failure;
  }
  PyObject *result = distance_vector_to_tuple (state, values, length);
  if (result) report_message (state, context, CRPX_LOGLEVEL_INFO, "Calculated branch-length distances");
  else report_error (state, context);
  Py_XDECREF (context);
  return result;

failure:
  free (values);
  report_error (state, context);
  Py_XDECREF (context);
  return NULL;
}

static PyObject *
treesignalc_generate_tree_space (PyObject *module, PyObject *args, PyObject *kwargs)
{
  static char *keywords[] = {"n_species", "chain_size", "n_spr", "seed", "context", NULL};
  TreesignalcState *state = PyModule_GetState (module);
  ContextObject *context;
  int n_species, chain_size, n_spr = 1;
  unsigned long long seed = 0;
  PyObject *seed_object = NULL, *requested = Py_None;
  if (!PyArg_ParseTupleAndKeywords (args, kwargs, "ii|iO$O:generate_tree_space", keywords,
                                    &n_species, &chain_size, &n_spr, &seed_object, &requested) ||
      !select_context (state, requested, NULL, &context)) return NULL;
  if (seed_object) {
    seed = PyLong_AsUnsignedLongLong (seed_object);
    if (PyErr_Occurred ()) { report_error (state, context); return NULL; }
  }
  if (n_species < 4 || n_species > INT_MAX / 2 || chain_size < 1 || n_spr < 1) {
    PyErr_SetString (PyExc_ValueError, "generation requires at least 4 species, 1 tree and 1 SPR move");
    report_error (state, context);
    return NULL;
  }
  TreeSpaceObject *result = (TreeSpaceObject *) TreeSpace_new (state->tree_space_type, NULL, NULL);
  if (!result) { report_error (state, context); return NULL; }
  result->space = genefam_module_generate_tree_space (n_species, chain_size, n_spr, seed);
  if (!result->space) {
    Py_DECREF (result);
    PyErr_SetString (state->error, "could not generate a tree space");
    report_error (state, context);
    return NULL;
  }
  result->context = (ContextObject *) Py_XNewRef ((PyObject *) context);
  result->rooted = 1;
  report_message (state, context, CRPX_LOGLEVEL_INFO, "Generated reference tree space");
  return (PyObject *) result;
}

static PyObject *
treesignalc_randomise_trees_with_spr_string (PyObject *module, PyObject *args, PyObject *kwargs)
{
  static char *keywords[] = {"newick", "n_copies", "n_spr", "context", NULL};
  TreesignalcState *state = PyModule_GetState (module);
  ContextObject *context;
  const char *newick;
  PyObject *requested = Py_None;
  int n_copies = 2, n_spr = 1;
  if (!PyArg_ParseTupleAndKeywords (args, kwargs, "s|ii$O:randomise_trees_with_spr", keywords,
                                    &newick, &n_copies, &n_spr, &requested) ||
      !select_context (state, requested, NULL, &context)) return NULL;
  if (!validate_newick_input (newick)) { report_error (state, context); return NULL; }
  if (n_copies < 0 || n_spr < 0) {
    PyErr_SetString (PyExc_ValueError, "copies and SPR moves cannot be negative");
    report_error (state, context);
    return NULL;
  }
  char *trees = genefam_module_randomise_trees_with_spr (newick, n_copies, n_spr);
  if (!trees) {
    PyErr_SetString (state->error, "could not expand trees with SPR neighbours");
    report_error (state, context);
    return NULL;
  }
  PyObject *result = PyUnicode_FromString (trees);
  free (trees);
  if (result) report_message (state, context, CRPX_LOGLEVEL_INFO, "Generated SPR neighbours");
  else report_error (state, context);
  return result;
}

static PyObject *
treesignalc_generate_spr_trees_string (PyObject *module, PyObject *args, PyObject *kwargs)
{
  static char *keywords[] = {"n_leaves", "n_iter", "n_spr", "context", NULL};
  TreesignalcState *state = PyModule_GetState (module);
  ContextObject *context;
  PyObject *requested = Py_None;
  int n_leaves, n_iter, n_spr;
  if (!PyArg_ParseTupleAndKeywords (args, kwargs, "iii|$O:generate_spr_trees", keywords,
                                    &n_leaves, &n_iter, &n_spr, &requested) ||
      !select_context (state, requested, NULL, &context)) return NULL;
  if (n_spr < 0) {
    PyErr_SetString (PyExc_ValueError, "SPR moves cannot be negative");
    report_error (state, context);
    return NULL;
  }
  char *trees = genefam_module_generate_spr_trees (n_leaves, n_iter, n_spr);
  if (!trees) {
    PyErr_SetString (state->error, "could not create a chain of SPR trees");
    report_error (state, context);
    return NULL;
  }
  PyObject *result = PyUnicode_FromString (trees);
  free (trees);
  if (result) report_message (state, context, CRPX_LOGLEVEL_INFO, "Generated SPR chain");
  else report_error (state, context);
  return result;
}

#define KEYWORD_METHOD(name, function, doc) {name, (PyCFunction) function, METH_VARARGS | METH_KEYWORDS, doc}
static PyMethodDef TreesignalcMethods[] = {
  KEYWORD_METHOD ("from_tree_spaces_lengths", treesignalc_from_tree_spaces_lengths,
    "Compare lengths on shared taxa or on explicitly mapped gene-copy coordinates."),
  KEYWORD_METHOD ("generate_tree_space", treesignalc_generate_tree_space,
    "Generate a native SPR chain with unit unrooted edge lengths and T1...Tn labels."),
  KEYWORD_METHOD ("from_tree_spaces", treesignalc_from_tree_spaces,
    "Calculate distances using reusable native TreeSpace objects."),
  KEYWORD_METHOD ("from_tree_spaces_rescale", treesignalc_from_tree_spaces_rescale,
    "Calculate theoretically rescaled distances using reusable native TreeSpace objects."),
  KEYWORD_METHOD ("from_tree_spaces_pvalue", treesignalc_from_tree_spaces_pvalue,
    "Calculate p-values and empirically rescaled distances using reusable native TreeSpace objects."),
  KEYWORD_METHOD ("fromtrees", treesignalc_fromtrees_string,
    "Legacy string-based API: parse Newick strings and calculate distances."),
  KEYWORD_METHOD ("fromtrees_rescale", treesignalc_fromtrees_rescale_string,
    "Legacy string-based API: parse Newick strings and calculate rescaled distances."),
  KEYWORD_METHOD ("fromtrees_pvalue", treesignalc_fromtrees_pvalue_string,
    "Legacy string-based API: parse Newick strings and calculate p-values."),
  KEYWORD_METHOD ("randomise_trees_with_spr", treesignalc_randomise_trees_with_spr_string,
    "Legacy string-based API: return Newick strings for SPR neighbours."),
  KEYWORD_METHOD ("generate_spr_trees", treesignalc_generate_spr_trees_string,
    "Legacy string-based API: return a Newick string containing an SPR tree chain."),
  {NULL, NULL, 0, NULL}
};
#undef KEYWORD_METHOD

static int
treesignalc_traverse (PyObject *module, visitproc visit, void *arg)
{
  TreesignalcState *state = PyModule_GetState (module);
  if (!state) return 0;
  Py_VISIT (state->error);
  Py_VISIT (state->tree_space_type);
  Py_VISIT (state->context_type);
  return 0;
}

static int
treesignalc_clear (PyObject *module)
{
  TreesignalcState *state = PyModule_GetState (module);
  if (!state) return 0;
  Py_CLEAR (state->error);
  Py_CLEAR (state->tree_space_type);
  Py_CLEAR (state->context_type);
  crpx_global_finalise (state->warnings);
  state->warnings = NULL;
  return 0;
}

static void
treesignalc_free (void *module)
{
  treesignalc_clear ((PyObject *) module);
}

static int
treesignalc_exec (PyObject *module)
{
  TreesignalcState *state = PyModule_GetState (module);
  state->warnings = crpx_global_init (1, "warning");
  if (!state->warnings) { PyErr_NoMemory (); return -1; }
  state->error = PyErr_NewException ("treesignal._treesignalc.error", PyExc_ValueError, NULL);
  if (!state->error || PyModule_AddObjectRef (module, "error", state->error) < 0) return -1;
  state->context_type = (PyTypeObject *) PyType_FromModuleAndSpec (module, &Context_spec, NULL);
  if (!state->context_type || PyModule_AddObjectRef (module, "Context", (PyObject *) state->context_type) < 0) return -1;
  state->tree_space_type = (PyTypeObject *) PyType_FromModuleAndSpec (module, &TreeSpace_spec, NULL);
  if (!state->tree_space_type || PyModule_AddObjectRef (module, "TreeSpace", (PyObject *) state->tree_space_type) < 0) return -1;
  return 0;
}

static PyModuleDef_Slot treesignalc_slots[] = {
  {Py_mod_exec, treesignalc_exec},
#if PY_VERSION_HEX >= 0x030c0000
  {Py_mod_multiple_interpreters, Py_MOD_PER_INTERPRETER_GIL_SUPPORTED},
#endif
  {0, NULL}
};

static struct PyModuleDef treesignalcmodule = {
  PyModuleDef_HEAD_INIT,
  .m_name = "_treesignalc",
  .m_doc = "Native tree structures and distance functions for treesignal.",
  .m_size = sizeof (TreesignalcState),
  .m_methods = TreesignalcMethods,
  .m_slots = treesignalc_slots,
  .m_traverse = treesignalc_traverse,
  .m_clear = treesignalc_clear,
  .m_free = treesignalc_free,
};

PyMODINIT_FUNC
PyInit__treesignalc (void)
{
  return PyModuleDef_Init (&treesignalcmodule);
}
