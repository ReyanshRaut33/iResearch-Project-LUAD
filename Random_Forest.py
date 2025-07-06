import pandas as pd
import numpy as np
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.model_selection import train_test_split
from sklearn.metrics import classification_report, confusion_matrix, mean_squared_error, r2_score

# === CLASSIFICATION ===

# Load expression data and stage labels
X = pd.read_csv("expression_matrix.csv", index_col=0)
y = pd.read_csv("labels.csv")["stage_group"]

# Split data into training and testing sets (stratify keeps class balance)
X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42, stratify=y)

# Initialize and train the Random Forest Classifier
rf_classifier = RandomForestClassifier(n_estimators=100, random_state=42)
rf_classifier.fit(X_train, y_train)

# Make predictions (classification)
y_pred_classifier = rf_classifier.predict(X_test)

# Evaluate classification
print("=== CLASSIFICATION RESULTS ===")
print("Confusion Matrix:")
print(confusion_matrix(y_test, y_pred_classifier))
print("\nClassification Report:")
print(classification_report(y_test, y_pred_classifier))


# === REGRESSION ===

# Generate dummy regression data
X_reg = np.random.rand(100, 5)
y_reg = 2 * X_reg[:, 0] + 3 * X_reg[:, 1] + np.random.randn(100) * 0.5

# Split regression data
X_train_reg, X_test_reg, y_train_reg, y_test_reg = train_test_split(X_reg, y_reg, test_size=0.2, random_state=42)

# Initialize and train the Random Forest Regressor
rf_regressor = RandomForestRegressor(n_estimators=100, random_state=42)
rf_regressor.fit(X_train_reg, y_train_reg)

# Make predictions (regression)
y_pred_reg = rf_regressor.predict(X_test_reg)

# Evaluate regression
print("\n=== REGRESSION RESULTS ===")
print("Mean Squared Error:", mean_squared_error(y_test_reg, y_pred_reg))
print("R² Score:", r2_score(y_test_reg, y_pred_reg))
