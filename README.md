# MUP: przerwanie zapory w Solinie

Projekt z przedmiotu *Modelowanie układów przepływowych*. Dwuwymiarowe równania płytkiej wody
z batymetrią, liczone schematem MPDATA (`PyMPDATA`) z podziałem Stranga jak w `shallow_water_2d.ipynb`
z zajęć. Teren z Copernicus DEM GLO-30, wyłom w zaporze sparametryzowany szerokością, położeniem i głębokością.

Notatnik `solina.ipynb` to zwięzłe sprawozdanie (ok. 2 strony A4): krótki opis modelu i danych, animacja h(x, y, t),
mapy zalania i opis wyników dla jednej wyrwy 300 m oraz trzech wyrw po 100 m w równych odstępach. Kod jest ukryty
w raporcie (przycisk **Kod** pokazuje źródło notatnika).

## Struktura

- `swe/solver.py`: solwer płytkiej wody (dno, suche komórki, tarcie Manninga)
- `swe/solina.py`: geometria: teren, założone dno zalewu, zapora i wyłom
- `swe/runs.py`: uruchamianie scenariusza i diagnostyki
- `scripts/prepare_terrain.py`: przygotowanie `data/solina_terrain.npz` z pliku GeoTIFF (lokalnie, plik DEM nie jest w repo)
- `.github/workflows/solina.yml`: GitHub Actions renderuje notatnik Quarto do jednego pliku HTML (wykresy SVG osadzone w środku), artefakt `solina-wyniki`

## Lokalnie

```
pip install -r requirements.txt
quarto render solina.ipynb --to html --execute
```

Całość liczy się ok. 4 minut na CPU.
