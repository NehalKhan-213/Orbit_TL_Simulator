# Orbit_TL_Simulator
# Orbital Thermoluminescence Simulator

**Nehal Khan — M.Tech, Department of Earth Sciences, IIT Kanpur**

---

## 🔴 Live Demo

▶ **[Open Simulator](https://NehalKhan-213.github.io/Orbit_TL_Simulator/interface_3.html)**

---

## About

This simulator reconstructs the pre-atmospheric heliocentric orbits of 
ordinary chondrite meteorites using thermoluminescence (TL) kinetic modelling.

Meteoroids orbit the Sun for millions of years. Their feldspar minerals 
accumulate TL signal from galactic cosmic ray (GCR) irradiation and lose 
signal through orbital heating (thermal decay) and quantum tunnelling 
(athermal fading). The equilibrium TL level depends directly on the orbit 
shape — this simulator shows that process in real time.

---

## How To Use

### Live browser
Click the Live Demo link above — no installation needed.

### Run locally
```bash
git clone https://github.com/NehalKhan-213/Orbit_TL_Simulator.git
cd Orbit_TL_Simulator
python run_orbital_sim.py
```

---

## Controls

| Control | Description |
|---------|-------------|
| ▶ PLAY / ⏸ PAUSE | Start or pause the simulation |
| ↺ RESET | Restart from t = 0 |
| Sim Speed | How fast simulation time advances |
| Orbit Speed | How fast meteoroid visually revolves |
| a (AU) | Semi-major axis — changes orbit size |
| e | Eccentricity — changes orbit shape |

Changing **a** or **e** immediately recomputes the TL evolution curve. 
Different orbits saturate at different TL levels — this is the core 
physics of the inverse modelling method.

---

## Files

| File | Description |
|------|-------------|
| `interface_3.html` | Interactive simulator — HTML + JavaScript |
| `run_orbital_sim.py` | Python local server launcher |
| `forward_code.m` | MATLAB forward model |
| `TLModel_GOK.m` | MATLAB GOK kinetic rate equation |
| `Kendrapara_allprams.xlsx` | Kinetic parameters for Kendrapara |

---

## Physical Model

### Radiative equilibrium temperature
T(r) = (α × 0.25 × H / ε × σ × r²)^(1/4)

α = 0.65, ε = 0.85 (Staley 1966), H = 1361 W/m²

### GOK Rate Equation (Biswas et al. 2018)
dn̄/dt = [Ḋ/D₀ × (1−n̄)ᵃ]       ← GCR growth − [s × exp(−E/kT) × n̄ᵇ]  ← Thermal decay 
− [s × exp(−ρ′^⅓ × r′) × n̄] ← Athermal fading
---

## Meteorite Samples Studied

| Sample | Type | Location | Year | CRE age (Ma) |
|--------|------|----------|------|--------------|
| Dhajala | H3.8 | Gujarat, India | 1976 | 6.2 ± 0.8 |
| Kendrapara | H5 | Odisha, India | 2003 | 4.5 ± 0.45 |
| Ararki | L5 | Rajasthan, India | Find 2001 | 7.2 ± 0.45 |
| Bansur | L6 | Rajasthan, India | 1892 | 9.5 ± 0.3 |

---

## References

1. Melcher (1981) — *Earth and Planetary Science Letters*, 52, 39–54
2. Biswas et al. (2018) — *Earth and Planetary Science Letters*, 495, 56–68
3. Biswas et al. (2020) — *Climate of the Past*, 16, 2075–2093
4. Biswas et al. (2011) — *Earth and Planetary Science Letters*, 304, 36–44
5. Huntley (2006) — *Journal of Physics: Condensed Matter*, 18, 1359–1365
6. Staley (1966) — *Journal of Geophysical Research*, 71, 5681

---

## Author

**Nehal Khan**  
M.Tech, Department of Earth Sciences, IIT Kanpur  

Supervisor: Prof. Rabiul H. Biswas  
Collaborators: Dr. P. Morthekai, Dr. Anil D. Shukla, Prof. Ashok K. Singhvi  
Lab assistance: Arbaz N. Pathan
