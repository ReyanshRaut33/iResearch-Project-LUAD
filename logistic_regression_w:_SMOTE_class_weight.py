import pandas as pd
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import classification_report, confusion_matrix
from sklearn.preprocessing import StandardScaler
from imblearn.over_sampling import SMOTE

# === Load data ===
X = pd.read_csv("expression_matrix.csv", index_col=0)
y = pd.read_csv("labels.csv")["stage_group"]

# === Preprocessing ===
# Scale features
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

# Train-test split with stratification to preserve class ratios
X_train, X_test, y_train, y_test = train_test_split(
    X_scaled, y, test_size=0.2, random_state=42, stratify=y
)

# === Apply SMOTE to balance minority class ===
smote = SMOTE(random_state=42)
X_train_resampled, y_train_resampled = smote.fit_resample(X_train, y_train)

# Show class distribution before and after
print("\nClass distribution before SMOTE:")
print(y_train.value_counts())
print("\nClass distribution after SMOTE:")
print(pd.Series(y_train_resampled).value_counts())

# === Train Random Forest Classifier ===
rf_classifier = RandomForestClassifier(n_estimators=100, random_state=42)
rf_classifier.fit(X_train_resampled, y_train_resampled)

# === Evaluate ===
y_pred = rf_classifier.predict(X_test)

print("\n=== Random Forest Results After SMOTE ===")
print("Confusion Matrix:")
print(confusion_matrix(y_test, y_pred))

print("\nClassification Report:")
print(classification_report(y_test, y_pred, zero_division=1))
