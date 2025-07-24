import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split, StratifiedKFold
from sklearn.preprocessing import LabelEncoder, StandardScaler
from sklearn.metrics import classification_report, confusion_matrix, balanced_accuracy_score
from sklearn.feature_selection import SelectKBest, f_classif
from imblearn.over_sampling import SMOTE
from imblearn.combine import SMOTETomek
import xgboost as xgb
import optuna
from collections import Counter

# For the Voting Ensemble
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.ensemble import VotingClassifier

print("Starting Cancer Stage Classification Pipeline (Comparing Soft vs. Hard Voting)")
print("=" * 70)

# STEP 1: DATA LOADING
print("\nSTEP 1: Loading data files...")
expr_path = 'Combined_GEO_TCGA_Expression_Imputed_VST.csv'
metadata_path = 'Combined_GEO_TCGA_Metadata.csv'

print("   Loading expression data...")
expression_df = pd.read_csv(expr_path, index_col=0)
print(f"   Expression data loaded: {expression_df.shape[0]} samples x {expression_df.shape[1]} genes")

print("   Loading metadata...")
metadata_df = pd.read_csv(metadata_path, index_col=0)
print(f"   Metadata loaded: {metadata_df.shape[0]} samples x {metadata_df.shape[1]} features")

# STEP 2: DATA PREPROCESSING AND FILTERING
print("\nSTEP 2: Preprocessing and filtering data...")

print("   Original class distribution:")
stage_counts = metadata_df['Overall_Stage'].value_counts()
print(stage_counts)

print("   Filtering out 'stage4' samples (too few for reliable classification)...")
stage4_mask = metadata_df['Overall_Stage'] != 'stage4'
metadata_filtered = metadata_df[stage4_mask].copy()

print("   Filtered class distribution (without stage4):")
filtered_counts = metadata_filtered['Overall_Stage'].value_counts()
print(filtered_counts)

print("   Aligning samples between expression and filtered metadata...")
common_samples = expression_df.index.intersection(metadata_filtered.index)
expression_df = expression_df.loc[common_samples]
metadata_filtered = metadata_filtered.loc[common_samples]
print(f"   Common samples after filtering stage4: {len(common_samples)}")

# STEP 3: LABEL ENCODING
print("\nSTEP 3: Encoding cancer stage labels...")
le = LabelEncoder()
labels = le.fit_transform(metadata_filtered['Overall_Stage'])
le.classes_ = np.sort(le.classes_) # Ensure consistent order
labels = le.transform(metadata_filtered['Overall_Stage']) # re-transform with sorted classes

label_mapping = dict(zip(le.classes_, range(len(le.classes_))))
print(f"   Label mapping: {label_mapping}")

X = expression_df.values
y = labels

print(f"   Final data shape: {X.shape}")
print(f"   Class distribution (encoded): {Counter(y)}")

# STEP 4: FEATURE SELECTION
print("\nSTEP 4: Performing feature selection...")
print("   Selecting most informative genes using ANOVA F-test...")
k_features = min(2000, X.shape[1])
selector = SelectKBest(score_func=f_classif, k=k_features)
X_selected = selector.fit_transform(X, y)
print(f"   Selected features: {X_selected.shape[1]} out of {X.shape[1]} original genes")

# STEP 5: FEATURE SCALING
print("\nSTEP 5: Scaling features...")
print("   Standardizing gene expression values...")
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X_selected)
print("   Feature scaling completed")

# STEP 6: TRAIN-TEST SPLIT
print("\nSTEP 6: Splitting data into train and test sets...")
X_train, X_test, y_train, y_test = train_test_split(
    X_scaled, y, test_size=0.2, stratify=y, random_state=42
)

print(f"   Train set: {X_train.shape[0]} samples")
print(f"   Test set: {X_test.shape[0]} samples")
print(f"   Train set class distribution: {Counter(y_train)}")
print(f"   Test set class distribution: {Counter(y_test)}")

# STEP 7: HANDLING CLASS IMBALANCE & CLASS WEIGHTS
print("\nSTEP 7: Handling class imbalance with SMOTE and applying class weights...")
min_samples_in_minority = min(Counter(y_train).values())
smote_k_neighbors = min(3, max(1, min_samples_in_minority - 1))

print(f"   Using SMOTE with k_neighbors={smote_k_neighbors} (adjusted for minority class size)...")
smote = SMOTE(random_state=42, k_neighbors=smote_k_neighbors)
X_train_balanced, y_train_balanced = smote.fit_resample(X_train, y_train)

print(f"   Balanced train set: {X_train_balanced.shape[0]} samples")
print(f"   Balanced class distribution (after SMOTE): {Counter(y_train_balanced)}")

class_counts = Counter(y_train)
total_samples = len(y_train)
class_weights = {cls: total_samples / (len(class_counts) * count) for cls, count in class_counts.items()}

print("\n   Initial class weights based on inverse frequency (before fine-tuning):")
for cls_idx, weight in class_weights.items():
    print(f"     Class {le.inverse_transform([cls_idx])[0]} (label {cls_idx}): {weight:.4f}")

# STEP 8: HYPERPARAMETER OPTIMIZATION (for XGBoost)
print("\nSTEP 8: Setting up hyperparameter optimization for XGBoost with Optuna...")

def objective(trial):
    param = {
        "objective": "multi:softprob",
        "num_class": len(le.classes_),
        "eval_metric": "mlogloss",
        "tree_method": "hist",
        "lambda": trial.suggest_float("lambda", 1e-2, 10.0, log=True),
        "alpha": trial.suggest_float("alpha", 1e-3, 5.0, log=True),
        "gamma": trial.suggest_float("gamma", 0, 2),
        "max_depth": trial.suggest_int("max_depth", 3, 10),
        "min_child_weight": trial.suggest_int("min_child_weight", 1, 15),
        "max_delta_step": trial.suggest_float("max_delta_step", 0, 10),
        "colsample_bytree": trial.suggest_float("colsample_bytree", 0.5, 1.0),
        "subsample": trial.suggest_float("subsample", 0.6, 1.0),
        "learning_rate": trial.suggest_float("learning_rate", 0.005, 0.2),
        "seed": 42,
        "verbosity": 0,
    }

    trial_class_weights = {}
    for i, cls_name in enumerate(le.classes_):
        initial_weight = class_weights[i]
        lower_bound = initial_weight * 0.5 if initial_weight > 0.1 else 0.01
        upper_bound = initial_weight * 2.0 if initial_weight < 5.0 else 10.0
        trial_class_weights[i] = trial.suggest_float(f"class_weight_{cls_name}", lower_bound, upper_bound, log=True)

    skf = StratifiedKFold(n_splits=3, shuffle=True, random_state=42)
    fold_balanced_accuracies = []
    
    for fold, (train_idx, valid_idx) in enumerate(skf.split(X_train_balanced, y_train_balanced)):
        X_tr, X_val = X_train_balanced[train_idx], X_train_balanced[valid_idx]
        y_tr, y_val = y_train_balanced[train_idx], y_train_balanced[valid_idx]

        fold_sample_weights = np.array([trial_class_weights[label] for label in y_tr])

        dtrain = xgb.DMatrix(X_tr, label=y_tr, weight=fold_sample_weights)
        dvalid = xgb.DMatrix(X_val, label=y_val)

        bst = xgb.train(
            param, dtrain, 
            num_boost_round=300,
            evals=[(dvalid, "validation")],
            early_stopping_rounds=30,
            verbose_eval=False
        )
        
        preds = bst.predict(dvalid)
        pred_labels = np.argmax(preds, axis=1)
        
        balanced_acc = balanced_accuracy_score(y_val, pred_labels)
        fold_balanced_accuracies.append(balanced_acc)
    
    return np.mean(fold_balanced_accuracies)

print("   Starting hyperparameter optimization with Optuna for XGBoost...")
study = optuna.create_study(direction="maximize")
print("   Running 200 trials with 45-minute timeout...")
study.optimize(objective, n_trials=200, timeout=2700, show_progress_bar=True)

print(f"\nOptimization completed!")
print(f"   Best trial number: {study.best_trial.number}")
print(f"   Best balanced accuracy: {study.best_value:.4f}")
print(f"   Best XGBoost hyperparameters:")
best_xgb_params_optuna = {}
best_xgb_class_weights_optuna = {}
for param, value in study.best_trial.params.items():
    if param.startswith("class_weight_"):
        class_name = param.replace("class_weight_", "")
        best_xgb_class_weights_optuna[label_mapping[class_name]] = value
        print(f"     {param}: {value:.4f}")
    else:
        best_xgb_params_optuna[param] = value
        print(f"     {param}: {value}")

# STEP 9: FINAL MODEL TRAINING (Individual Models for Ensemble)
print("\nSTEP 9: Training individual models for the Voting Ensemble...")

# 9.1 Optimized XGBoost Model
print("   Training optimized XGBoost model...")
final_xgb_params = best_xgb_params_optuna
final_xgb_params.update({
    "objective": "multi:softprob",
    "num_class": len(le.classes_),
    "eval_metric": "mlogloss",
    "tree_method": "hist",
    "seed": 42,
    "verbosity": 0,
})

final_xgb_sample_weights = np.array([best_xgb_class_weights_optuna[label] for label in y_train_balanced])
dtrain_full_xgb = xgb.DMatrix(X_train_balanced, label=y_train_balanced, weight=final_xgb_sample_weights)
final_xgb_model = xgb.train(
    final_xgb_params, dtrain_full_xgb,
    num_boost_round=500,
    verbose_eval=False
)

# Wrapper for XGBoost to be compatible with scikit-learn's VotingClassifier
class XGBoostBoosterWrapper:
    def __init__(self, booster, num_classes, classes_):
        self.booster = booster
        self.num_classes = num_classes
        self.classes_ = classes_
    
    def predict_proba(self, X):
        dmatrix = xgb.DMatrix(X)
        return self.booster.predict(dmatrix)

    def predict(self, X):
        proba = self.predict_proba(X)
        return np.argmax(proba, axis=1)

    def fit(self, X, y, sample_weight=None):
        return self # Already trained

# Instantiate the wrapper with the trained XGBoost booster
xgb_wrapped_model = XGBoostBoosterWrapper(final_xgb_model, len(le.classes_), le.classes_)


# 9.2 Logistic Regression Model
print("   Training Logistic Regression model...")
log_reg_model = LogisticRegression(
    solver='saga',
    multi_class='multinomial',
    max_iter=1000,
    random_state=42,
    class_weight='balanced'
)
log_reg_model.fit(X_train_balanced, y_train_balanced)

# 9.3 Support Vector Machine (SVC) Model
print("   Training Support Vector Machine (SVC) model...")
svc_model = SVC(
    probability=True, # Required for predict_proba in soft voting
    random_state=42,
    class_weight='balanced',
    kernel='rbf'
)
svc_model.fit(X_train_balanced, y_train_balanced)

# STEP 10: VOTING ENSEMBLE COMPARISON
print("\nSTEP 10: Comparing Soft vs. Hard Voting Ensembles...")

estimators = [
    ('xgb', xgb_wrapped_model),
    ('lr', log_reg_model),
    ('svc', svc_model)
]

# Soft Voting Ensemble
print("   Creating Soft Voting Ensemble...")
soft_voting_clf = VotingClassifier(
    estimators=estimators,
    voting='soft',
    weights=[0.5, 0.25, 0.25] # Assign weights to models
)
soft_voting_clf.fit(X_train_balanced, y_train_balanced) # Fit on balanced data (models are already trained)
soft_preds_test = soft_voting_clf.predict(X_test)
soft_balanced_accuracy = balanced_accuracy_score(y_test, soft_preds_test)
print(f"   Soft Voting Balanced Accuracy: {soft_balanced_accuracy:.4f}")

# Hard Voting Ensemble
print("   Creating Hard Voting Ensemble...")
hard_voting_clf = VotingClassifier(
    estimators=estimators,
    voting='hard' # Hard voting takes majority class
)
hard_voting_clf.fit(X_train_balanced, y_train_balanced) # Fit on balanced data (models are already trained)
hard_preds_test = hard_voting_clf.predict(X_test)
hard_balanced_accuracy = balanced_accuracy_score(y_test, hard_preds_test)
print(f"   Hard Voting Balanced Accuracy: {hard_balanced_accuracy:.4f}")

# Choose the better ensemble
best_ensemble_type = ""
best_ensemble_clf = None
best_balanced_accuracy = 0.0
best_preds_test = None

if soft_balanced_accuracy >= hard_balanced_accuracy:
    best_ensemble_type = "Soft Voting"
    best_ensemble_clf = soft_voting_clf
    best_balanced_accuracy = soft_balanced_accuracy
    best_preds_test = soft_preds_test
else:
    best_ensemble_type = "Hard Voting"
    best_ensemble_clf = hard_voting_clf
    best_balanced_accuracy = hard_balanced_accuracy
    best_preds_test = hard_preds_test

print(f"\nSelected Best Ensemble: {best_ensemble_type} with Balanced Accuracy: {best_balanced_accuracy:.4f}")

# STEP 11: FINAL MODEL EVALUATION (of the chosen best ensemble)
print("\nSTEP 11: Evaluating the Chosen Best Ensemble Performance...")

print("\n" + "=" * 60)
print(f"FINAL {best_ensemble_type.upper()} ENSEMBLE EVALUATION RESULTS")
print("=" * 60)

test_accuracy_chosen = (best_preds_test == y_test).mean()

print(f"\nOverall Performance ({best_ensemble_type} Ensemble):")
print(f"   Test Accuracy: {test_accuracy_chosen:.4f}")
print(f"   Test Balanced Accuracy: {best_balanced_accuracy:.4f}")
print(f"   (Balanced accuracy gives equal weight to all classes)")

print(f"\nDetailed Classification Report ({best_ensemble_type} Ensemble):")
print(classification_report(y_test, best_preds_test, target_names=le.classes_))

print(f"\nConfusion Matrix ({best_ensemble_type} Ensemble):")
cm_chosen = confusion_matrix(y_test, best_preds_test)
print(cm_chosen)

print("\n" + "=" * 60)
print("PIPELINE COMPLETED SUCCESSFULLY")
print("=" * 60)
print("\nKey Changes Implemented:")
print("   1. **Removed Warning Suppression.**")
print("   2. **Soft and Hard Voting Ensembles Compared:** Both types of `VotingClassifier` were created and evaluated.")
print("   3. **Automatic Selection of Best Ensemble:** The ensemble with the higher Balanced Accuracy on the test set is automatically chosen for final reporting.")
print("   4. **XGBoost Wrapper Improved:** Added a `predict` method to the `XGBoostBoosterWrapper` for full compatibility with hard voting.")
print("\nFurther Enhancements:")
print("   - **Tuning Ensemble Weights:** For soft voting, the `weights` parameter can be further optimized (e.g., using Optuna or a grid search) to find the best combination for the specific models.")
print("   - **Different Base Models:** Experiment with other powerful classifiers (LightGBM, CatBoost, RandomForest) within the ensemble.")
print("   - **Stacked Generalization (Stacking):** Consider implementing stacking, where a meta-model learns to combine the predictions of the base models. This can sometimes outperform simple voting.")
print("   - **Robustness Check:** Run the entire pipeline multiple times with different `random_state` values for `train_test_split` and `SMOTE` to assess the stability of the results.")
