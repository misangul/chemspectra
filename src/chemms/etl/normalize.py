from __future__ import annotations
from typing import List
import numpy as np
from chemms.datamodel import Peak

def normalize_peaks(peaks: List[Peak], top_n: int | None = None) -> List[Peak]:
    if not peaks: return []
    arr = np.array([(p.mz, p.intensity) for p in peaks], dtype=float)
    arr = arr[arr[:,1] > 0]
    if arr.size == 0: return []
    arr[:,1] = arr[:,1] / arr[:,1].max()
    if top_n is not None and arr.shape[0] > top_n:
        idx = np.argsort(arr[:,1])[::-1][:top_n]
        arr = arr[idx]; arr = arr[np.argsort(arr[:,0])]
    return [Peak(mz=float(m), intensity=float(i)) for m,i in arr]

def spectrum_hash(peaks: List[Peak], bin_size: float = 0.01) -> str:
    if not peaks: return ""
    arr = np.array([(round(p.mz/bin_size)*bin_size, p.intensity) for p in peaks], dtype=float)
    arr = arr[np.argsort(arr[:,0])]
    import hashlib; m = hashlib.sha1(); m.update(arr.tobytes()); return m.hexdigest()
