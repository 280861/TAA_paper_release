# WSS metric battery — post-processing (PRE/POST TAA)

Spočítá baterii WSS-odvozených metrik z posteru *"From Redundant Metrics to New Insight"*
(Brzobohatý, Gajdošík, Procházka, IT4I) na hrudní aortě. Identicky pro PRE i POST → srovnání.

## Závislosti
```
pip install numpy scipy pyvista
```
(Na Karolině: načti Python modul s VTK/pyVista, nebo si udělej venv. Čtení 50 časů jen stěny
je lehké — stačí login node nebo malý job.)

## Vstup
Dokončený běh s **reconstructovanými časy posledního cyklu** (u 3 cyklů T=1 s → t 2.0–3.0)
a zapsaným polem `wallShearStress` (vektor) na stěnách `lumen_patch0`, `lumen_patch1`.
→ tj. spustit AŽ po `reconstructPar`.

## Spuštění
```bash
# POST
python wss_battery.py --case /home/vprochazka/cfd/TAA_case_01 \
       --t-start 2.0 --t-end 3.0 --out wss_POST

# PRE (stejné parametry kvůli srovnatelnosti)
python wss_battery.py --case /home/vprochazka/cfd/TAA_CASE_PRE \
       --t-start 2.0 --t-end 3.0 --out wss_PRE
```

## Výstup
- `wss_*.vtp` — všechna per-point/cell pole pro ParaView (TAWSS, OSI, RRT, ECAP, transWSS,
  CFI, WSSangle_deg, DCI, HFR, TSVI, POD_m1..m5_mag, POD_E1/reff/entropy_localST, HI_DCI_POD)
- `wss_*_summary.json` / `.csv` — globální skaláry (POD E1/reff/entropy, area-vážené průměry
  všech polí, maxima, **LSA_frac** = podíl plochy s TAWSS < 10 % průměru)

## Metriky
| skupina | metriky |
|---|---|
| klasické | TAWSS, OSI, RRT, ECAP |
| směrové | transWSS, CFI, WSS angle (disperze °), DCI |
| temporální | TSVI, HFR |
| globální POD | POD E1, reff, entropy, m1–m5 mag |
| lokální ST-POD | POD E1/reff/entropy localST, HI·DCI·POD |

## Parametry k doladění na reálných datech
- `--fc` HFR cutoff [Hz] — slaď s posterem (default 5 Hz pro T=1 s).
- `--t-start/--t-end` — přesný poslední cyklus.
- `--st-radius` (default 3 mm) a `--st-downsample` — lokální ST-POD je nejnáročnější;
  pro velkou stěnu zrychli `--st-downsample 4` nebo zvětši radius opatrně.
- `--no-localpod` / `--no-tsvi` — rychlý běh bez nejtěžších částí.

## Ověřeno
Matematika metrik otestována na syntetických datech (limitní případy):
ustálený směr → OSI≈0/DCI≈1; oscilace podél osy → OSI≈0.5/DCI≈1; rotace → DCI≈0/vysoký CFI;
HFR rozliší 1 vs 10 Hz; POD E1/entropy dominantní→1/0, rovnoměrné→nízké/1.

## Pozn. / odchylky od posteru
- **TSVI** používá povrchovou divergenci (pyVista gradient) ~ aproximace posterova
  lokálního least-squares operátoru. Pro publikaci ověřit/sladit metodu.
- **Cross-case PCA + Spearman + autoencoder** z posteru zde NEjsou — dávají smysl až na
  kohortě (poster má 20 ICA), ne na 2 případech. Až bude víc case, doplníme.
