import pandas as pd
from sklearn.model_selection import train_test_split, GridSearchCV, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import classification_report, f1_score, make_scorer
import os # To check for file existence

# Import SMOTE
from imblearn.over_sampling import SMOTE
from collections import Counter # To easily view class distributions

# --- Define File Paths for Merged Data ---
# IMPORTANT: Make sure these paths are correct for where your R script saved the files.
# If they are in the same directory as this Python script, you can just use the filenames.
combined_expr_file = "Combined_GEO_TCGA_Expression_Imputed_VST.csv"
combined_meta_file = "Combined_GEO_TCGA_Metadata.csv"

# --- Load Merged Data ---
print("--- Loading Merged Data ---")

if not os.path.exists(combined_expr_file):
    print(f"Error: Expression file not found at {combined_expr_file}. Please ensure the R merging script ran successfully and check the path.")
    exit()

if not os.path.exists(combined_meta_file):
    print(f"Error: Metadata file not found at {combined_meta_file}. Please ensure the R merging script ran successfully and check the path.")
    exit()

X_merged = pd.read_csv(combined_expr_file, index_col=0)
meta_merged = pd.read_csv(combined_meta_file, index_col=0)

print(f"Loaded combined expression data: {X_merged.shape[0]} samples, {X_merged.shape[1]} genes.")
print(f"Loaded combined metadata: {meta_merged.shape[0]} samples, {meta_merged.shape[1]} columns.")

# --- Prepare Labels (y) ---
# The 'Overall_Stage' column in your combined metadata contains the labels
if 'Overall_Stage' not in meta_merged.columns:
    print("Error: 'Overall_Stage' column not found in the combined metadata.")
    print("Available columns in metadata:", meta_merged.columns.tolist())
    print("Please ensure your R merging script correctly produced this column.")
    exit()

y_merged = meta_merged['Overall_Stage']

# --- Align X and y based on common sample IDs ---
# This is a critical step to ensure expression data and labels match perfectly
common_samples = list(set(X_merged.index) & set(y_merged.index))

if not common_samples:
    print("Error: No common sample IDs found between merged expression and metadata. Cannot proceed.")
    print("Please check row names (sample IDs) in both CSVs.")
    exit()

X_aligned = X_merged.loc[common_samples].copy()
y_aligned = y_merged.loc[common_samples].copy()

# Ensure the order of samples is the same for X and y
X_aligned = X_aligned.reindex(y_aligned.index)

print(f"Data aligned: {X_aligned.shape[0]} samples, {X_aligned.shape[1]} genes, {len(y_aligned)} labels.")
print("Unique stages in combined dataset:", y_aligned.unique())
print("Stage distribution in combined dataset:\n", y_aligned.value_counts())

# --- Train/test split ---
# Stratify by 'y_aligned' to ensure proportional representation of stages in train and test sets
X_train, X_test, y_train, y_test = train_test_split(X_aligned, y_aligned, stratify=y_aligned, random_state=42, test_size=0.2)

print(f"\nTrain set size (original): {X_train.shape[0]} samples, Test set size: {X_test.shape[0]} samples")
print("Train set stage distribution (original):\n", y_train.value_counts().sort_index())
print("Test set stage distribution:\n", y_test.value_counts().sort_index())

# --- Apply SMOTE to the training data ---
print("\n--- Applying SMOTE to training data ---")
print(f"Original training set distribution: {Counter(y_train)}")

# Define SMOTE. You can experiment with k_neighbors (default is 5).
# For very small classes (like stage4 with only 4 total samples), SMOTE might fail
# if k_neighbors is too high. It needs at least k_neighbors + 1 samples to work.
# If a class has fewer than k_neighbors + 1 samples, SMOTE won't oversample it.
# You might need to adjust k_neighbors or consider merging very small classes if SMOTE fails.
smote = SMOTE(random_state=42)

try:
    X_train_resampled, y_train_resampled = smote.fit_resample(X_train, y_train)
    print(f"Resampled training set distribution: {Counter(y_train_resampled)}")
    # Use resampled data for scaling and model training
    X_train_for_scaling = X_train_resampled
    y_train_for_model = y_train_resampled
except ValueError as e:
    print(f"WARNING: SMOTE could not be applied. This often happens if a class has too few samples for k_neighbors. Error: {e}")
    print("Proceeding without SMOTE. Consider merging very small classes (e.g., 'stage4').")
    # Fallback to original training data if SMOTE fails
    X_train_for_scaling = X_train
    y_train_for_model = y_train

# --- Scale features ---
scaler = StandardScaler()
# Fit scaler on the (potentially resampled) training data
X_train_scaled = scaler.fit_transform(X_train_for_scaling)
# Transform test data using scaler fitted on training data
X_test_scaled = scaler.transform(X_test)

# --- KNN model with Grid Search CV ---
model = KNeighborsClassifier()
params = {"n_neighbors": [3, 5, 7, 9], "weights": ["distance", "uniform"]}

# Use StratifiedKFold to maintain class proportions across folds
# Important: StratifiedKFold will operate on the resampled data distribution.
# scoring="f1_weighted" is good for imbalanced datasets
# n_jobs=-1 uses all available CPU cores for the grid search
clf = GridSearchCV(model, params, cv=StratifiedKFold(n_splits=5), scoring="f1_weighted", n_jobs=-1, verbose=1)

# Fit GridSearchCV on the resampled training data
clf.fit(X_train_scaled, y_train_for_model)

print("\nBest params for KNN:", clf.best_params_)
y_pred = clf.predict(X_test_scaled) # Predict on the original, unresampled test data
print("\nClassification report for KNN (using combined data after SMOTE):")
print(classification_report(y_test, y_pred))

# Optional: You can also evaluate the f1-score directly if you want
# print(f"\nWeighted F1-score on test set: {f1_score(y_test, y_pred, average='weighted')}")