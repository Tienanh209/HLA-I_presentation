# -*- coding: utf-8 -*-
"""Bảng kết quả metrics.csv. Khoá (exp, model, test_set, seed): chạy lại thì bỏ qua dòng đã có."""
from __future__ import annotations

import os

import pandas as pd


class ResultStore:
    def __init__(self, path):
        self.path = path
        self.rows = pd.read_csv(path).to_dict("records") if os.path.exists(path) else []
        self.done = {(r["exp"], r["model"], r["test_set"], r["seed"]) for r in self.rows}

    def has(self, exp, model, test_set, seed):
        return (exp, model, test_set, seed) in self.done

    def add(self, row):
        self.rows.append(row)
        self.done.add((row["exp"], row["model"], row["test_set"], row["seed"]))
        pd.DataFrame(self.rows).to_csv(self.path, index=False)

    def frame(self):
        return pd.DataFrame(self.rows)

    def find(self, exp, model, test_set, seed):
        r = [x for x in self.rows if x["exp"] == exp and x["model"] == model
             and x["test_set"] == test_set and x["seed"] == seed]
        return r[-1] if r else None
