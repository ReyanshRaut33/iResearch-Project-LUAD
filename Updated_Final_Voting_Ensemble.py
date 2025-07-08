# voting_ensemble.py
import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import VotingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import classification_report

# Load data
X = pd.read_csv("expression_matrix_stage1_vs_234_with_normal.csv", index_col=0)
y = pd.read_csv("labels_stage1_vs_234_with_normal.csv", index_col=0)["stage_group"]

# Split and scale
X_train, X_test, y_train, y_test = train_test_split(X, y, stratify=y, test_size=0.2, random_state=42)
scaler = StandardScaler()
X_train_scaled = scaler.fit_transform(X_train)
X_test_scaled = scaler.transform(X_test)

# Define best-tuned models (based on earlier results)
knn = KNeighborsClassifier(n_neighbors=5, weights='distance')
rf = RandomForestClassifier(n_estimators=100, max_depth=10, min_samples_split=2, class_weight="balanced", random_state=42)
lr = LogisticRegression(C=0.1, solver='lbfgs', max_iter=1000, class_weight="balanced", random_state=42)

# Hard Voting Ensemble
voting = VotingClassifier(
    estimators=[("knn", knn), ("rf", rf), ("lr", lr)],
    voting="hard"  # change to "soft" if all models support predict_proba
)

voting.fit(X_train_scaled, y_train)
y_pred = voting.predict(X_test_scaled)

print("Classification report for VotingClassifier:")
print(classification_report(y_test, y_pred))

import joblib

# Save the trained voting ensemble model
joblib.dump(voting, "voting_classifier_model.pkl")

# Save the scaler used for data preprocessing
joblib.dump(scaler, "scaler.pkl")
