# random_forest_model.py
import pandas as pd
from sklearn.model_selection import train_test_split, GridSearchCV, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import classification_report

# Load data
X = pd.read_csv("expression_matrix_stage1_vs_234_with_normal.csv", index_col=0)
y = pd.read_csv("labels_stage1_vs_234_with_normal.csv", index_col=0)["stage_group"]

# Train/test split
X_train, X_test, y_train, y_test = train_test_split(X, y, stratify=y, random_state=42, test_size=0.2)

# Scale
scaler = StandardScaler()
X_train_scaled = scaler.fit_transform(X_train)
X_test_scaled = scaler.transform(X_test)

# RandomForest model
model = RandomForestClassifier(class_weight="balanced", random_state=42)
params = {
    "n_estimators": [100, 200],
    "max_depth": [None, 10, 20],
    "min_samples_split": [2, 5]
}

clf = GridSearchCV(model, params, cv=StratifiedKFold(5), scoring="f1_weighted", n_jobs=-1)
clf.fit(X_train_scaled, y_train)

print("Best params for RandomForest:", clf.best_params_)
y_pred = clf.predict(X_test_scaled)
print("\nClassification report for RandomForest:")
print(classification_report(y_test, y_pred))
