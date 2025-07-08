# logistic_model.py
import pandas as pd
from sklearn.model_selection import train_test_split, GridSearchCV, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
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

# Logistic Regression
model = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42)
params = {"C": [0.1, 1, 10], "solver": ["lbfgs"]}

clf = GridSearchCV(model, params, cv=StratifiedKFold(5), scoring="f1_weighted", n_jobs=-1)
clf.fit(X_train_scaled, y_train)

print("Best params for LogisticRegression:", clf.best_params_)
y_pred = clf.predict(X_test_scaled)
print("\nClassification report for LogisticRegression:")
print(classification_report(y_test, y_pred))
