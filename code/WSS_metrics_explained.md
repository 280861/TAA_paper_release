# WSS-odvozené hemodynamické metriky — význam a přínos pro aortu

Detailní popis baterie z posteru *„From Redundant Metrics to New Insight"*
(Brzobohatý, Gajdošík, Procházka, IT4I) a její význam pro CFD hrudní aorty (PRE/POST TAA).
Všechny metriky se počítají z časově rozlišeného **WSS vektoru** τ(t) na stěně cévy za
**poslední srdeční cyklus**. WSS (wall shear stress) = tečné smykové napětí, kterým proudící
krev působí na endotel; je to hlavní mechanický podnět, na který endotel reaguje (remodelace,
zánět, aterogeneze, trombóza).

Hlavní myšlenka posteru: **klasické metriky (TAWSS/OSI/RRT/ECAP) jsou navzájem silně
korelované — částečně redundantní** (popisují v podstatě „nízký a oscilující smyk"). Směrové,
spektrální a modální (POD) metriky nesou **ne-redundantní** informaci, a obohacují tak prostor
příznaků pro srovnání, risk stratifikaci a strojové učení. Pro aortu to znamená: použít celou
baterii, ne jen TAWSS/OSI, dá citlivější a úplnější popis rozdílu PRE vs POST.

---

## 1. Klasické metriky

**TAWSS — Time-Averaged Wall Shear Stress**
Časový průměr velikosti WSS přes cyklus. Měří, jak silný smyk endotel v daném místě průměrně
zažívá.
*Význam pro aortu:* **nízký TAWSS** = pomalé/stagnující proudění u stěny — typické pro
aneurysmatický vak (PRE), spojené s aterogenezí, degradací stěny a sklonem k tvorbě nástěnného
trombu. Po stentgraftu (POST) by se měl TAWSS ve vyřazeném vaku normalizovat / vak se vyřadí
z cirkulace. Rozdíl PRE→POST kvantifikuje „hemodynamickou nápravu".

**OSI — Oscillatory Shear Index** (0–0,5)
Míra, jak moc WSS během cyklu **mění směr** (osciluje/obrací se). 0 = stálý jednosměrný smyk,
0,5 = úplné obrácení.
*Význam pro aortu:* **vysoký OSI** značí narušené, vratné proudění — recirkulační zóny ve vaku,
okolí okrajů stentgraftu, větvení. Koreluje s endoteliální dysfunkcí a oslabením stěny. POST by
měl OSI snížit (hladší proudění).

**RRT — Relative Residence Time**
Kombinuje nízký TAWSS a vysoký OSI do indexu „jak dlouho částice setrvávají u stěny"
(RRT = 1/((1−2·OSI)·TAWSS)). Vysoký RRT = stáza.
*Význam pro aortu:* zvýrazňuje místa **dlouhého kontaktu krve se stěnou** — vak (PRE) s rizikem
trombózy a akumulace LDL; landing zóny stentgraftu. POST: vyřazení vaku → pokles RRT.

**ECAP — Endothelial Cell Activation Potential** (= OSI/TAWSS)
Zvýrazňuje místa s **vysokou oscilací a zároveň nízkým smykem** — tedy nejzranitelnější endotel.
*Význam pro aortu:* marker náchylné stěny; vysoký ECAP v aneurysmatu bývá dáván do souvislosti
s růstem/rizikem ruptury. Dobrý souhrnný „rizikový" index pro PRE/POST porovnání.

---

## 2. Směrové metriky

Pracují s **odchylkou okamžitého WSS od středního směru** ê = τ̄/|τ̄|. Zachycují
multidirekcionalitu, kterou TAWSS (jen velikost) ani OSI (jen návratnost) nevidí.

**transWSS — Transverse WSS**
Časový průměr složky WSS **kolmé na střední směr** proudění. Měří příčný/křížový smyk.
*Význam pro aortu:* vysoký v **helikálním/vírovém** proudění — oblouk aorty (sekundární proudění),
recirkulace ve vaku. Multidirekcionální smyk je samostatně spojován s aterogenezí. PRE vak →
vysoký transWSS; POST → usměrněné proudění grafem.

**CFI — Cross-Flow Index** (= Σ wₖ|sin θₖ|)
Bezrozměrná míra, jak moc okamžitý WSS **vybočuje ze středního směru**, nezávisle na velikosti
(čistá směrovost).
*Význam pro aortu:* identifikuje směrově nestabilní oblasti i tam, kde je smyk slabý — doplňuje
transWSS (ten je vážený velikostí).

**WSS angle (úhlová disperze, °)**
Časový rozptyl úhlu směru WSS. Vysoká hodnota = směr smyku se přes cyklus hodně mění.
*Význam pro aortu:* nestabilní/multidirekcionální smyk — víry ve vaku, sekundární proudění
v oblouku.

**DCI — Directional Coherence Index** (0–1)
Z SVD matice jednotkových směrů WSS: DCI = 1 − σ₂/σ₁. Vysoké = WSS drží podél **jedné hlavní osy**
(koherentní), nízké = směry rozprostřené v 3D (chaotické).
*Význam pro aortu:* zásadní doplněk k OSI — **rozliší osovou oscilaci** (tam-a-zpět podél jedné
osy: vysoký OSI, ale DCI stále vysoké) od **skutečně 3D chaotické recirkulace** (nízké DCI).
Vak velkého aneurysmatu (PRE) → nízké DCI; zdravý přímý úsek → vysoké DCI.

---

## 3. Temporální / spektrální metriky

**TSVI — Temporal Surface Vector Instability**
Časová variabilita **povrchové divergence** jednotkového WSS pole (∇ₛ·u). Zachycuje, kde se
near-wall proudění dynamicky **odtrhává a znovu přilíná** (kontrakce/expanze smykového pole).
*Význam pro aortu:* zvýrazňuje **separačně-reattachmentové zóny** — krček vaku, okraje
stentgraftu. V kardiovaskulární literatuře nově spojováno s endoteliální permeabilitou a
aterogenezí; citlivý marker lokální nestability.

**HFR — High-Frequency Ratio**
Podíl časové energie velikosti WSS nad zvolenou mezní frekvencí fc (z FFT). Zachycuje **rychlé
fluktuace** = přechod k turbulenci / vortex shedding.
*Význam pro aortu:* při Re_peak ~4800 a ve velkém vaku vzniká v systole **přechodová turbulence**
a odtrhávání vírů → vysoký HFR. PRE (velké aneurysma) → více vysokofrekvenčního obsahu; POST →
laminarizace. (Cutoff fc je třeba sladit s metodikou posteru — kalibrujeme tak, aby HFR vyšlo
v rozsahu ~0–0,6, jak bylo na posteru.)

---

## 4. Modální metriky — POD (hlavní přínos posteru)

**POD (Proper Orthogonal Decomposition)** rozloží časoprostorové WSS pole na ortogonální **módy**
seřazené podle energie. 1. mód = dominantní koherentní vzor proudění. Z energetických frakcí pᵢ
se počítají skaláry, z vlastních vektorů prostorové mapy módů.

**POD E1** — energie v 1. módu. Vysoké → proudění ovládá **jeden organizovaný, periodický vzor**
(jednoduché). Nízké → energie rozptýlená do mnoha módů (složité, neuspořádané).
*Aorta:* hladké/usměrněné proudění → vysoké E1; turbulentní vak → nízké E1.

**POD reff** — efektivní rank = exp(entropie) = **efektivní počet aktivních módů**. Kvantifikátor
složitosti.
*Aorta:* aneurysma zvyšuje reff (více koexistujících struktur).

**POD entropy** (0–1) — rozprostření energie přes módy (0 = jeden mód, 1 = rovnoměrné/složité).
*Aorta:* míra nepořádku/komplexity near-wall dynamiky.

**POD m1–m5 mag** — **prostorové mapy** síly jednotlivých módů na stěně. Lokalizují koherentní
struktury (nátokový jet, recirkulační zóna, vortex shedding) — kde přesně na stěně „žijí".
*Aorta:* ukáže, které části vaku/grafu nesou dominantní vs. vyšší (nestabilní) módy.

**Lokální ST-POD** (POD E1/reff/entropy localST) — totéž počítané v **okolí každého bodu** →
prostorová mapa **lokální složitosti** proudění ve vysokém rozlišení.
*Aorta:* přesně zaměří **ohniska** komplexního proudění (krček, okraje stentu, větve), ne jen
globální průměr.

**HI·DCI·POD** = (1−DCI)(1−E1_localST)·entropy_localST — **kombinovaný index narušeného proudění**:
vysoký tam, kde je smyk směrově nekoherentní **a** není dominantní jeden mód **a** lokálně složitý.
*Aorta:* jediná mapa, která zvýrazní **nejvíce hemodynamicky narušené oblasti stěny** — kandidát
na „rizikovou mapu" pro PRE/POST i pro ML.

---

## 5. Co z toho plyne pro náš PRE/POST TAA

Očekávaný obraz (hypotéza, kterou baterie kvantifikuje):

| | PRE (velké aneurysma) | POST (po stentgraftu) |
|---|---|---|
| TAWSS | nízký ve vaku (stáza) | normalizovaný, vak vyřazen |
| OSI / RRT / ECAP | vysoké (recirkulace, trombus, zranitelná stěna) | snížené |
| transWSS / CFI / WSS angle | vysoké (3D víry) | nižší (usměrněno) |
| DCI | nízké (chaotická 3D recirkulace) | vyšší (koherentní osa) |
| TSVI / HFR | vysoké (separace, přechodová turbulence) | nižší (laminarizace) |
| POD E1 / reff / entropy | E1 nízké, reff/entropy vysoké (složité) | E1 vyšší, jednodušší |

Baterie tak umožní:

1. **Kvantifikovat „hemodynamickou nápravu"** po TEVAR (PRE→POST) jednotně a srovnatelně.
2. **Lokalizovat reziduální riziko** — landing zóny stentgraftu, místa náchylná k endoleaku,
   větvení, kde i POST zůstává narušené proudění.
3. **Obohatit příznaky** o ne-redundantní směrové/spektrální/modální metriky (oproti pouhému
   TAWSS/OSI), což je cenné pro pozdější kohortu a ML/risk modely (cílový směr posteru).

---

## 6. Důležité výhrady (do diskuze)

- Tyto metriky jsou **asociativní markery** převážně z mozkové/koronární/karotické literatury;
  prahy a klinický význam pro **hrudní aortu** nejsou univerzálně ustálené — interpretovat opatrně.
- WSS je **citlivé na rozlišení sítě u stěny a na reologii** (zde Newtonská krev) — pro
  publikaci ideálně doložit nezávislost na síti (mesh independence) u WSS.
- **PRE/POST jednoho pacienta je ilustrativní**, ne statisticky silné; baterie je připravená na
  rozšíření na kohortu (kde teprve dává smysl cross-case PCA/Spearman a autoencoder z posteru).
- Metriky se počítají z **posledního cyklu** (po odeznění počátečních transientů) — proto je
  nutný dokončený 3-cyklový běh.
