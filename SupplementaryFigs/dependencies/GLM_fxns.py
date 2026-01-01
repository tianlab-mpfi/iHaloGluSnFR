#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 29 07:49:46 2025

@author: tjahjonon
"""
import numpy as np
import pandas as pd
from scipy.stats import mode


def pivotdf(df, colpivot):
    photometry_mat = df.pivot_table(
        #index=['Animal', 'trial'],
        index=['Animal', 'trial', 'Align'],
        columns='poke.time',
        values=colpivot,
        aggfunc='first'
    )

    # Drop the index to get a clean 2D matrix (Animal x trial info is gone)
    photometry_mat = photometry_mat.reset_index(drop=True)
    photometry_mat = photometry_mat.iloc[:, 1:] #drop the first column bc there are nans
    return photometry_mat

def binmatrix(mat, binsize, agg_option):
    n_rows, n_cols=mat.shape
    n_bins=n_cols//binsize
    if n_cols % binsize != 0:
        print(f"Warning: trimming last {n_cols % binsize} columns to fit evenly into bins of size {binsize}.")
    mat_trimmed=mat.iloc[:, :n_bins * binsize].to_numpy()
    mat_binned=mat_trimmed.reshape(n_rows, n_bins, binsize)
    
    if agg_option == 'mean':
        mat_binned = np.nanmean(mat_binned, axis=2)
    elif agg_option == 'median':
        mat_binned = np.nanmedian(mat_binned, axis=2)
    elif agg_option == 'mode':
        mat_binned = mode(mat_binned, axis=2, nan_policy='omit')[0].squeeze()
    elif agg_option == 'any1':
        mat_binned = (np.nanmean(mat_binned, axis=2) > 0).astype(int)
    return mat_binned
    
