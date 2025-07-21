import pandas as pd
from sklearn.model_selection import train_test_split, GridSearchCV, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import classification_report, f1_score, make_scorer

import os # To check for file existence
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

# Load expression data (features)
X_merged = pd.read_csv(combined_expr_file, index_col=0)
# Load metadata (labels)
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
print("Unique stages in combined dataset (after alignment):\n", y_aligned.unique())
print("Stage distribution in combined dataset (after alignment):\n", y_aligned.value_counts().sort_index())


# --- Train/test split ---
# Stratify by 'y_aligned' to ensure proportional representation of stages in train and test sets
X_train, X_test, y_train, y_test = train_test_split(X_aligned, y_aligned, stratify=y_aligned, random_state=42, test_size=0.2)

print(f"\nTrain set size: {X_train.shape[0]} samples, Test set size: {X_test.shape[0]} samples")
print("Train set stage distribution:\n", y_train.value_counts().sort_index())
print("Test set stage distribution:\n", y_test.value_counts().sort_index())

# --- Scale features ---
scaler = StandardScaler()
X_train_scaled = scaler.fit_transform(X_train)
X_test_scaled = scaler.transform(X_test)

# --- Logistic Regression model with Grid Search CV ---
# class_weight="balanced" automatically adjusts weights inversely proportional to class frequencies
# max_iter increased to help convergence for potentially complex datasets
model = LogisticRegression(max_iter=2000, class_weight="balanced", random_state=42) # Increased max_iter

# Parameters for GridSearchCV. You can expand C if needed.
# 'lbfgs' is a good default solver for 'balanced' class_weight and L2 penalty (default).
params = {"C": [0.01, 0.1, 1, 10, 100], "solver": ["lbfgs"]} # Added more C values for tuning

# Use StratifiedKFold to maintain class proportions across folds in cross-validation
# scoring="f1_weighted" is robust for multi-class imbalanced datasets
# n_jobs=-1 uses all available CPU cores for the grid search
clf = GridSearchCV(model, params, cv=StratifiedKFold(n_splits=5), scoring="f1_weighted", n_jobs=-1, verbose=1)
clf.fit(X_train_scaled, y_train)

print("\nBest params for LogisticRegression:", clf.best_params_)
y_pred = clf.predict(X_test_scaled)

print("\nClassification report for LogisticRegression (using combined data):")
print(classification_report(y_test, y_pred))

# Optional: Print weighted F1-score for quick reference
print(f"\nWeighted F1-score on test set: {f1_score(y_test, y_pred, average='weighted'):.2f}")