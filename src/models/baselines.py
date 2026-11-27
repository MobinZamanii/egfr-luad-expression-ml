"""Reference models that any expression model must beat."""
from __future__ import annotations
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

def clinical_model(cat=("sex", "smoking", "stage"), num=("age",)):
    pre = ColumnTransformer([
        ("cat", OneHotEncoder(handle_unknown="ignore", drop="if_binary"), list(cat)),
        ("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), list(num))])
    return Pipeline([("pre", pre), ("clf", LogisticRegression(max_iter=2000))])

def single_gene_model(gene="EGFR"):
    pre = ColumnTransformer([("g", StandardScaler(), [gene])])
    return Pipeline([("pre", pre), ("clf", LogisticRegression(max_iter=2000))])

def batch_only_model():
    pre = ColumnTransformer([("b", OneHotEncoder(handle_unknown="ignore"), ["scan_batch"])])
    return Pipeline([("pre", pre), ("clf", LogisticRegression(max_iter=2000))])

def clinical_plus_gene_model(gene="EGFR", cat=("sex", "smoking", "stage"), num=("age",)):
    pre = ColumnTransformer([
        ("cat", OneHotEncoder(handle_unknown="ignore", drop="if_binary"), list(cat)),
        ("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), list(num)),
        ("g", StandardScaler(), [gene])])
    return Pipeline([("pre", pre), ("clf", LogisticRegression(max_iter=2000))])
