"""Protein hash: the vault convention (modelseed_vault ProteinSequence(strip_ending_star=True))."""

from __future__ import annotations

import hashlib
import re

HASH_RE = re.compile(r"[0-9a-f]{64}")


def normalize(sequence: str) -> str:
    """Upper-case and strip one trailing '*'. Internal '*' and '-' are kept."""
    s = sequence.strip().upper()
    return s[:-1] if s.endswith("*") else s


def protein_hash(sequence: str) -> str:
    return hashlib.sha256(normalize(sequence).encode()).hexdigest()


def is_hash(value: str) -> bool:
    return HASH_RE.fullmatch(value) is not None
