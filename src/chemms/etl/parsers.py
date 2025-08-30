from __future__ import annotations
from typing import Iterable
from pathlib import Path
from chemms.datamodel import Spectrum, Peak
from chemms.etl.normalize import normalize_peaks, spectrum_hash

def parse_mgf(path: str | Path, source: str) -> Iterable[Spectrum]:
    path = Path(path); block = {}; peaks = []
    def emit(counter: int):
        if not peaks: return None
        sp = Spectrum(
            source=source,
            spectrum_id=block.get("SPECTRUMID") or block.get("TITLE") or f"{source}:{path.name}:{counter}",
            ms_level=int(block.get("MSLEVEL", "2")),
            peaks=normalize_peaks(peaks),
            precursor_mz=float(block["PEPMASS"].split()[0]) if "PEPMASS" in block else None,
            adduct=block.get("ADDUCT"),
            polarity=block.get("IONMODE"),
            ionization=block.get("IONIZATION") or None,
            collision_energy=block.get("COLLISIONENERGY") or block.get("COLLISION_ENERGY"),
            instrument=block.get("INSTRUMENT"),
            resolution_type=None,
            retention_time=float(block["RTINSECONDS"])/60.0 if "RTINSECONDS" in block else None,
            raw_file=str(path),
            meta=block.copy()
        ); sp.spectrum_hash = spectrum_hash(sp.peaks); return sp
    counter = 0
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.upper().startswith("BEGIN IONS"):
                block = {}; peaks = []; continue
            if line.upper().startswith("END IONS"):
                counter += 1; sp = emit(counter); 
                if sp: yield sp
                continue
            if "=" in line:
                k,v = line.split("=",1); block[k.strip().upper()] = v.strip()
            else:
                try:
                    m,i = line.split()[:2]; peaks.append(Peak(mz=float(m), intensity=float(i)))
                except Exception: pass

def parse_msp(path: str | Path, source: str) -> Iterable[Spectrum]:
    path = Path(path); block = {}; peaks = []
    def emit(counter: int):
        if not peaks: return None
        v = block.get("MSLEVEL") or block.get("MS LEVEL") or "2"
        try: level = int(str(v).split()[0])
        except Exception: level = 2
        sp = Spectrum(
            source=source,
            spectrum_id=block.get("SPECTRUMID") or block.get("NAME") or f"{source}:{path.name}:{counter}",
            ms_level=level,
            peaks=normalize_peaks(peaks),
            precursor_mz=float(block.get("PRECURSORMZ") or block.get("PRECURSOR M/Z") or "0") or None,
            adduct=block.get("ADDUCT"),
            polarity=block.get("IONMODE") or block.get("ION MODE"),
            ionization=block.get("IONIZATION"),
            collision_energy=block.get("COLLISIONENERGY") or block.get("COLLISION ENERGY"),
            instrument=block.get("INSTRUMENT"),
            resolution_type=None,
            retention_time=None,
            raw_file=str(path),
            meta=block.copy()
        ); sp.spectrum_hash = spectrum_hash(sp.peaks); return sp
    counter = 0
    def flush():
        nonlocal counter, peaks, block
        if not peaks: return
        counter += 1; sp = emit(counter)
        if sp: yield sp
        peaks = []; block = {}
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line: 
                yield from flush(); 
                continue
            if ":" in line and not line[0].isdigit():
                k,v = line.split(":",1); block[k.strip().upper()] = v.strip(); continue
            if line[0].isdigit():
                try:
                    m,i = line.split()[:2]; peaks.append(Peak(mz=float(m), intensity=float(i)))
                except Exception: pass
        if peaks: 
            yield from flush()
