# MUP: przerwanie zapory w Solinie

Projekt z przedmiotu *Modelowanie układów przepływowych*. Dwuwymiarowe równania płytkiej wody
z batymetrią, liczone schematem MPDATA (`PyMPDATA`) z podziałem Stranga jak w `shallow_water_2d.ipynb`
z zajęć. Teren z Copernicus DEM GLO-30, wyłom w zaporze sparametryzowany szerokością, położeniem i głębokością.

Notatnik `solina.ipynb` to zwięzłe sprawozdanie (2 strony A4, PDF przez Quarto i Typst, wykresy SVG): krótki opis
modelu i danych, wybrane klatki h(x, y, t), wypływ przez wyrwy i mapy zalania dla jednej wyrwy 300 m oraz trzech wyrw
po 100 m w równych odstępach. Pełna animacja zapisuje się jako osobny plik `solina_animacja.gif`, do którego odsyła PDF.

## Struktura

- `swe/solver.py`: solwer płytkiej wody (dno, suche komórki, tarcie Manninga)
- `swe/solina.py`: geometria: teren, założone dno zalewu, zapora i wyłom
- `swe/runs.py`: uruchamianie scenariusza i diagnostyki
- `scripts/prepare_terrain.py`: przygotowanie `data/solina_terrain.npz` z pliku GeoTIFF (lokalnie, plik DEM nie jest w repo)
- `.github/workflows/solina.yml`: GitHub Actions wykonuje notatnik i publikuje dwa artefakty: `sprawozdanie` (`solina.pdf`) i `animacja` (`solina_animacja.gif`)

## Lokalnie

```
pip install -r requirements.txt
quarto render solina.ipynb --to typst --execute
```

Całość liczy się ok. 5 minut na CPU.
