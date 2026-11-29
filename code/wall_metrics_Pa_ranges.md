# Wall metriky — rozsahy pro ParaView figury (fyzikalni Pa)

Recept: nacti wss_*_Pa.vtp -> CellDataToPointData -> barvi pole nize.
Custom Range (P5-P95), Discretize=12, Specular=0.2, stejny rozsah v OBOU oknech.
Zdroj: PRE CSV (P5-P95, spolecne thoracic+abdominal), prepocet na Pa.

## PRIMARY WSS
| pole             | Custom Range   | Scale  | jednotka | popisek        |
|------------------|----------------|--------|----------|----------------|
| TAWSS_Pa         | 0.007 - 0.26   | Log    | Pa       | TAWSS [Pa]     |
| wallShearStress_Pa | 0.0006 - 0.24| Log    | Pa       | WSS [Pa]       |
| transWSS_Pa      | 0.0015 - 0.11  | Log    | Pa       | transWSS [Pa]  |
| OSI              | 0.009 - 0.43   | Linear | -        | OSI            |

## THROMBOGENIC / RESIDENCE
| pole      | Custom Range | Scale | jednotka | popisek       |
|-----------|--------------|-------|----------|---------------|
| RRT_Pa-1  | 6.8 - 547    | Log   | Pa-1     | RRT [Pa-1]    |
| ECAP_Pa-1 | 0.15 - 41    | Log   | Pa-1     | ECAP [Pa-1]   |
| CFI       | 0.099 - 0.72 | Linear| -        | CFI           |
| WSSangle_deg | 8.3 - 75  | Linear| deg      | WSS angle (deg)|

## TOPOLOGICAL / SPECTRAL
| pole | Custom Range | Scale | jednotka | popisek    |
|------|--------------|-------|----------|------------|
| DCI  | 0.17 - 0.84  | Linear| -        | DCI        |
| HFR  | 0.017 - 0.34 | Linear| -        | HFR        |
| TSVI | 1.1 - 281    | Log   | m-1      | TSVI (m-1) |

## POD MODY (x1060 -> Pa)
| pole            | Custom Range  | Scale | popisek          |
|-----------------|---------------|-------|------------------|
| POD_m1_mag_Pa   | 0.034 - 0.10  | Log   | POD mode 1 (Pa)  |
| POD_m2_mag_Pa   | 0.077 - 0.74  | Log   | POD mode 2 (Pa)  |
| POD_m3_mag_Pa   | 0.15 - 0.78   | Log   | POD mode 3 (Pa)  |
| POD_m4_mag_Pa   | 0.12 - 0.37   | Log   | POD mode 4 (Pa)  |
| POD_m5_mag_Pa   | 0.079 - 0.44  | Log   | POD mode 5 (Pa)  |

## POD SKALARY (bezrozmerne, localST varianty, beze zmeny)
| pole                | Custom Range | Scale | popisek           |
|---------------------|--------------|-------|-------------------|
| POD_E1_localST      | 0.66 - 1.0   | Linear| POD E1 localST    |
| POD_reff_localST    | 1.0 - 2.0    | Linear| POD reff localST  |
| POD_entropy_localST | 0.003 - 0.18 | Linear| POD entropy localST|

## Poznamky
- POD skalary a topologie (DCI, HFR, TSVI) se NEPREVADI na Pa (bezrozmerne / m-1).
- POD MODY se prevadi (x1060) - nesou jednotku WSS.
- Log: pole >2 rady. Linear: bezrozmerne / uzky rozsah.
- Custom Range orizne single-cell extremy -> vidi se struktura.
- Filozofie barev: cervena = vysoka hodnota (ne "rizikove"), stejna colormapa vsude.
- Rozsahy z PRE pokryvaji i POST (PRE ma silnejsi extremy).
