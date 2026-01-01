#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 29 06:45:54 2025

@author: tjahjonon adapted from Daigo's code'
"""
# %% import libraries
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
mpl.rcParams['font.family'] = 'Helvetica'
mpl.rcParams['font.sans-serif'] = ['Helvetica']
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedShuffleSplit
from sklearn.model_selection import cross_validate
from GLM_fxns import * 
from joblib import Parallel, delayed
from scipy.stats import sem
from scipy.stats import ttest_rel


# %% load csv and restructure
#ogdf=pd.read_csv('../250529_sixanimals_align.csv', low_memory=False)
#ogdf=pd.read_csv('../250428_dualcolorspeakeron_7animals.csv', low_memory=False)
ogdf=pd.read_csv('../expertfilt_speakon_newcol.csv', low_memory=False)
test=ogdf[(ogdf['Learning'] == 'Late')]
min_max_trial_time = (
    test
    .groupby(['Animal', 'trial'])['trial.time']
    .max()
    .min()
) # result is 12.45 seconds, which is the shortest trial in the dataset

speakeroff = ogdf[
    (ogdf['Learning'] == 'Late') &
    (ogdf['sensor'] == 'Halo')  &
    (ogdf['trial.time']>0)&
    (ogdf['trial.time']<6)
]


# Count unique (Animal, trial) combos
n_unique = test[['Animal']].drop_duplicates().shape[0]
print(n_unique)
#before 1202 total trials


####


speakeroff = speakeroff.rename(columns={'trial.time': 'poke.time'}) #for speaker on alignemtn


# %% 
def run_one_animal(animal, speakeroff):
    print(f'Running animal: {animal}')
    df_animal = speakeroff[speakeroff['Animal'] == animal]
    # Pivot to get the matrix
    photometry_mat=pivotdf(df_animal, 'dfFP_dFF_baseline_ztrial')
    action_mat=pivotdf(df_animal, 'Disp') #Speakoff or Disp
    
    # Step 1: Get original timepoints as floats
    orig_times = photometry_mat.columns.astype(float).to_numpy()
    
    # Step 2: Compute bin onset times
    binsize = 4
    n_bins = len(orig_times) // binsize
    photometry_bin_onset = orig_times[:n_bins * binsize].reshape(n_bins, binsize)[:, 0]
    freezing_bin_onset=photometry_bin_onset
    
    
    
    
    # bin matrices
    phot_mat_binned=binmatrix(photometry_mat, binsize, 'mean') #bin of size 4 means 200 ms per bin
    action_mat_binned=binmatrix(action_mat, binsize, 'any1') #'any1')
    
    n_trials, n_bin_photometry=phot_mat_binned.shape
    n_bin_action = action_mat_binned.shape[1]
    
    # Regression set up
    shuffle = False # True # choose shuffling or not
    num_regressor = 4 # number of time bins to be used as regressor
    step_regressor = 1 # step size to select the next regressors 
    	#if step_regressor 1, use adjacent time bins
    
    # Initialize the Logistic Regression model
    clf = LogisticRegression(random_state=0, max_iter=1000, penalty='l2')
    
    # Initialize the cross validaition strategy
    sss = StratifiedShuffleSplit(n_splits=100, test_size=0.5, random_state=0)
    
    # apply regression for each combination fo time bins
    idxs_bin_regressor = list(range(0, n_bin_photometry-num_regressor+1, step_regressor)) # index of time bin to be used as 1st regressor
    n_bin_regressor = len(idxs_bin_regressor)
    n_bin_response = n_bin_action
    
    auc_mat = np.zeros((n_bin_response, n_bin_regressor))
    accuracy_mat = np.zeros((n_bin_response, n_bin_regressor))
    intercept_mat = np.zeros((n_bin_response, n_bin_regressor))
    coef_mat_3d = np.zeros((n_bin_response, n_bin_regressor, num_regressor))
    
    #%% Loop to run regression, modified slightly from Daigo's code
    # for i_bin_response in range(n_bin):
    for i_bin_response in range(n_bin_response): #just looking at all time bins (31)
        response_vec = action_mat_binned[:, i_bin_response] #now we are filtering by one trial and one time bin!! individually choose time bin
        #but actually using 5 adjacent time bins this is only for freezing
    
        for i_bin_regressor, idx_bin_regressor in enumerate(idxs_bin_regressor): #go over entire photometry signal 
        #i_bin_regressor is just the counter, idx_bin_regressor is just within idxs_bin_regressor
            regressor_mat = phot_mat_binned[:, idx_bin_regressor:(idx_bin_regressor+num_regressor)]
    
            #print(f'{i_bin_response}th / {n_bin_response} bins (response), {i_bin_regressor}th / {n_bin_regressor} bins (regressor)')
    
            # apply GLM
            X = regressor_mat
    
            if shuffle:
                # prepare shuffled data
                rng = np.random.default_rng(seed=42)
                perm = rng.permutation(X.shape[0])
                X = X[perm, :]
            
            y = response_vec
    
            # if respose vector does not contain both 0 and 1, skip for this bin### 
            #all animals for all trials are either freezing or not at a certain time bin, weed out those #############
    
            if np.sum(y==0) < 2 or np.sum(y==1) < 2:
                auc = np.nan
                accuracy = np.nan
                intercept = np.nan
                coef = np.nan
                continue
    
            ######################### #this is all for just logistic regression (not linear)
    
            # cv_results = cross_validate(clf, X, y, cv=sss, scoring='roc_auc', return_train_score=True)
            cv_results = cross_validate(clf, X, y, cv=sss, scoring=['accuracy','roc_auc'], return_train_score=True, return_estimator=True) 
            	#X is extracted matrix from photometry
            	#y is from freezing
            	#this is the real part!
    
    
            accuracy = cv_results['test_accuracy'].mean() #how well photometry can predict
            auc = cv_results['test_roc_auc'].mean() #auc of roc curve actually use this for how well the classifier can distinguish freeze or not
            	#just use this
            if np.isnan(auc):
                continue
            intercept = np.array([cv_results['estimator'][i_cv].intercept_ for i_cv in range(len(cv_results['estimator']))]).mean()
            coef = np.array([cv_results['estimator'][i_cv].coef_ for i_cv in range(len(cv_results['estimator']))]).mean(axis=0)
    
            # store obtained result
            auc_mat[i_bin_response, i_bin_regressor] = auc
            accuracy_mat[i_bin_response, i_bin_regressor] = accuracy
            intercept_mat[i_bin_response, i_bin_regressor] = intercept
            coef_mat_3d[i_bin_response, i_bin_regressor, :] = coef
   
    #print("Finished animal: {animal}")
    return auc_mat, accuracy_mat, intercept_mat
#%%run in parallel
animals = speakeroff['Animal'].unique() #new
n_animals = len(animals) #new

results = Parallel(
    n_jobs=8,        # adjust for your machine
    verbose=10
)(
    delayed(run_one_animal)(animal, speakeroff)
    for animal in animals
)
  
auc_mats, accuracy_mats, intercept_mats = map(
    lambda x: np.stack(x, axis=0),
    zip(*results)
)

np.save("251219_Halo_speakon_Disp_auc_mats.npy", auc_mats)
np.save("251219_Halo_speakon_Disp_accuracy_mats.npy", accuracy_mats)
np.save("251219_Halo_speakon_Disp_intercept_mats.npy", intercept_mats)


#%% Visualize results
auc_mat = np.nanmean(auc_mats, axis=0)  # shape: (n_bin_response, n_bin_regressor)
accuracy_mat = np.nanmean(accuracy_mats, axis=0)  # shape: (n_bin_response, n_bin_regressor)
intercept_mat = np.nanmean(intercept_mats, axis=0)  # shape: (n_bin_response, n_bin_regressor)


#
bin_step = photometry_bin_onset[1] - photometry_bin_onset[0]

viz_mat_list = [auc_mat, accuracy_mat, intercept_mat]  # matrices to visualize
viz_range_list = [[0.5, 0.8], [0.5, 1], [-1, 1]]       # range of values to visualize
viz_title_list = ['AUC of ROC curve', 'Accuracy', 'Intercept term in coefficients']  # titles

time_line_list = [0]  # red dashed reference lines

viz_time_range = [0, 5]
viz_time_range_photometry = viz_time_range
viz_time_range_freezing = viz_time_range

fig, axs = plt.subplots(1, 3, figsize=(20, 5))

# Get correct x (photometry) bin edges: start of each regressor window
x_edges = photometry_bin_onset[idxs_bin_regressor] #left edges
x_edges = np.append(x_edges, x_edges[-1] + bin_step) #adds right edge

# Get correct y (freezing) bin edges: start of each freezing bin
y_edges = freezing_bin_onset
y_edges = np.append(y_edges, y_edges[-1] + bin_step)

# Visualize each matrix
for i_viz_mat, (viz_mat, viz_range, viz_title) in enumerate(zip(viz_mat_list, viz_range_list, viz_title_list)):
    ax = axs[i_viz_mat]
    pc = ax.pcolormesh(
        x_edges,
        y_edges,
        viz_mat,
        vmin=viz_range[0],
        vmax=viz_range[1],
        cmap='viridis'
    )
    # Add diagonal red line (y = x)
    min_val = max(x_edges[0], y_edges[0])
    max_val = min(x_edges[-1], y_edges[-1])
    ax.plot([min_val, max_val], [min_val, max_val], 'r--', linewidth=1.5)
    ax.set_xlim(viz_time_range_photometry)
    ax.set_ylim(viz_time_range_freezing)
    
    # Reference lines
    [ax.axvline(x=time_line, color='r', linestyle='--') for time_line in time_line_list]
    [ax.axhline(y=time_line, color='r', linestyle='--') for time_line in time_line_list]
    
    ax.set_xlabel('Time from speaker on- photometry')
    ax.set_ylabel('Time from speaker on- Speakoff')
    ax.set_title(viz_title)
    fig.colorbar(pc, ax=ax)
    
plt.savefig("../251219_acrossanimals_4_4_5sec_Halo.pdf", format='pdf') 
plt.show()

#%% Summarise along the diagonal

ny, nx = auc_mats.shape[1], auc_mats.shape[2]  # response bins, regressor bins
ii, jj = np.meshgrid(np.arange(ny), np.arange(nx), indexing='ij')

# Lag in bins
lag = jj - ii

# Range of lags to include
max_lag = min(ny, nx) - 1
lags = np.arange(-max_lag, max_lag + 1)


# mean_auc_by_lag = []
# std_auc_by_lag = []

# for l in lags:
#     vals = auc_mats[:, lag == l]     # (n_animals, n_points)

#     # collapse within animal
#     animal_means = np.nanmean(vals, axis=1)

#     # summarize across animals
#     mean_auc_by_lag.append(np.nanmean(animal_means))
#     std_auc_by_lag.append(np.nanstd(animal_means))

# lag_time = lags * bin_step
# mean_auc_by_lag = np.array(mean_auc_by_lag)
# std_auc_by_lag = np.array(std_auc_by_lag)

# plt.figure(figsize=(6, 4))
# plt.plot(lag_time, mean_auc_by_lag, linewidth=2, label='Mean AUC')
# plt.fill_between(lag_time, 
#                  mean_auc_by_lag - std_auc_by_lag,
#                  mean_auc_by_lag + std_auc_by_lag,
#                  color='blue', alpha=0.3, label='±SD')
# plt.axvline(0, color='r', linestyle='--')
# plt.axhline(0.5, color='k', linestyle=':')
# plt.xlabel("Lag (s)")
# plt.ylabel("Mean ROC AUC")
# plt.title("Diagonal-aligned decoding performance")
# plt.xlim(-2, 2)
# plt.legend()
# plt.show()




###
mask = (freezing_bin_onset >= 2.8) & (freezing_bin_onset <= 3.1)  # length ny


mean_auc_by_lag = []
std_auc_by_lag = []

for l in lags:
    # lag is shape (ny, nx)
    lag_mask = (lag == l)          # shape (ny, nx)
    combined_mask = lag_mask & mask[:, None]  # apply y-range mask to rows
    
    # Select values for this lag and y-range
    vals = auc_mats[:, combined_mask]  # shape (n_animals, n_selected_points)
    
    # Collapse within each animal
    animal_means = np.nanmean(vals, axis=1)
    
    # Collapse across animals
    mean_auc_by_lag.append(np.nanmean(animal_means))
    std_auc_by_lag.append(np.nanstd(animal_means))

lag_time = lags * bin_step
mean_auc_by_lag = np.array(mean_auc_by_lag)
std_auc_by_lag = np.array(std_auc_by_lag)

plt.figure(figsize=(6, 4))
plt.plot(lag_time, mean_auc_by_lag, linewidth=2, label='Mean AUC')
plt.fill_between(lag_time, 
                 mean_auc_by_lag - std_auc_by_lag,
                 mean_auc_by_lag + std_auc_by_lag,
                 color='blue', alpha=0.3, label='±SD')
plt.axvline(0, color='r', linestyle='--')
plt.axhline(0.5, color='k', linestyle=':')
plt.xlabel("Lag (s)")
plt.ylabel("Mean ROC AUC")
plt.title("Diagonal-aligned decoding performance (y = 2.8–3.1)")
plt.xlim(-2, 2)
plt.legend()
plt.show()




## this means across whole diagonal
# rows = []
# for i_animal, animal in enumerate(animals):
#     for l_idx, l in enumerate(lags):
#         vals = auc_mats[i_animal, lag == l]  # select diagonal points for this lag
#         mean_val = vals.mean()  # collapse across multiple points at this lag
#         rows.append({'Animal': animal, 'Lag': lag_time[l_idx], 'MeanAUC': mean_val})

# df_r = pd.DataFrame(rows)

#df_r.to_csv("../251219_Halo_Disp_auc_by_lag_per_animal.csv", index=False)

## this is means only looking at small time window #####
y_mask = (freezing_bin_onset >= 2.8) & (freezing_bin_onset <= 3.1)  # length = ny

rows = []
for i_animal, animal in enumerate(animals):
    for l_idx, l in enumerate(lags):
        # lag == l selects points along this lag
        lag_mask = (lag == l)          # shape (ny, nx)
        
        # apply y-range mask to rows (ny)
        combined_mask = lag_mask & y_mask[:, None]  # broadcast y_mask across columns
        
        # select values
        vals = auc_mats[i_animal, combined_mask]
        
        if vals.size > 0:
            mean_val = vals.mean()  # collapse across selected points
            rows.append({'Animal': animal, 'Lag': lag_time[l_idx], 'MeanAUC': mean_val})

df_r = pd.DataFrame(rows)

# Export CSV
df_r.to_csv("../251219_Halo_Disp_auc_by_lag_per_animal_y28_31.csv", index=False)


