# Copyright (C) 2016-2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

from . import _treesignalc
from .analysis import _context_options

import dendropy
import numpy


def _topology_newick(tree):
    """Write topology for the legacy parser, which expects unquoted labels."""
    return tree.as_string(schema="newick", suppress_edge_lengths=True).rstrip().replace("'", "")


class TreeSignal(object):
    """
    This basic class contains generates a common coordinate system for gene families based on reference species trees.

    Its main parts are the __init__ (for initial setup) and __call__ (for generation of feature matrix), and does not
    need to store the gene tree info, only the reference (a.k.a. anchoring) species trees.

    -- Currently this class only works to test the algos in development
    """
    sp_trees = None
    sp_string = None
    context = None
    replicates = 1
    spectrum_fromtrees = _treesignalc.fromtrees_rescale # default is to use rescaled distances
    #TODO: work with shortened taxa names

    def __init__(self, sp_trees = None, replicates = 1, *, context=None):
        """ if replicates is zero, then we use non-scaled distances; if replicate is one, then we use theoretical upper
        bounds to normalise distances; otherwise we use p-value normalisation
        """
        _context_options(context)
        self.context = context
        if (replicates > 1) and (replicates < 4):
            replicates = 4 # too few samples to estimate bounds
        self.replicates = replicates 
        if self.replicates == 0:
            self.spectrum_fromtrees = _treesignalc.fromtrees # default is to use rescaled distances
        if self.replicates > 1:
            self.spectrum_fromtrees = _treesignalc.fromtrees_pvalue # default is to use rescaled distances
        if sp_trees is not None:
            self.update_spstring_from_trees(sp_trees = sp_trees)

    def __call__(self, genetree = None, string = False):
        options = _context_options(self.context)
        replicate_args = (self.replicates,) if self.replicates > 1 else ()
        if genetree is None:
            spectra = [self.spectrum_fromtrees(_topology_newick(tree), self.sp_string,
                                             *replicate_args, **options)
                       for tree in self.sp_trees]
            return numpy.array(spectra)
        if not string:
            genetree = _topology_newick(genetree)
        return numpy.array(self.spectrum_fromtrees(genetree, self.sp_string, *replicate_args, **options))

    def update_sptrees_from_string(self, sp_string = None):
        self.sp_string = sp_string
        self.sp_trees = dendropy.TreeList.get( data=self.sp_string.replace("'", ""), schema="newick", preserve_underscores=True)

    def update_spstring_from_trees(self, sp_trees = None):
        self.sp_trees = dendropy.TreeList(sp_trees)
        self.sp_string = _topology_newick(self.sp_trees[0])
        for i in range (1,len(self.sp_trees)):
            self.sp_string += _topology_newick(self.sp_trees[i])

    def generate_sptrees(self, n_species = 16, chain_size = 100, n_spr = 1):
        if n_species < 4:
            n_species = 4
        if chain_size < 2:
            chain_size = 2
        self.sp_string = _treesignalc.generate_spr_trees(n_species, chain_size, n_spr, **_context_options(self.context))
        #self.sp_trees = dendropy.TreeList.get( data=self.sp_string, schema="newick", preserve_underscores=True, quote_underscores=False)
        self.sp_trees = dendropy.TreeList.get( data=self.sp_string, schema="newick", preserve_underscores=True)
