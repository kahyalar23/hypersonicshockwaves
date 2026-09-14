# Hipersonik Sok Dalgalarini Kolayca Ogren

Mach 5 ve uzerinde havaya ne oldugunu hesaplayan ve resmeden, baslangic dostu
bir Python projesi.

## 30 saniyede fikir

Yavas giden bir arac yaklasirken hava kenara cekilebilir. Arac sesten cok daha
hizli giderse hava yeterince cabuk kacmaz ve sikisir. Bu ince, sikismis bolgeye
**sok dalgasi** denir.

Bu projede dort temel olayi inceleyebilirsin:

| Olay | Cok basit benzetme | Sonuc |
|---|---|---|
| Normal sok | Havadan bir duvara duz carpmak | Basinc ve sicaklik cok artar |
| Egik sok | Havayi acili bir bicakla yarmak | Akis doner, daha az kayip olur |
| Genisleme yelpazesi | Havanin bir kose etrafinda yayilmasi | Akis hizlanir ve sogur |
| Yay soku | Kut bir burnun onundeki kavisli dalga | Sok, govdenin onunde durur |

## Hizli baslangic

Windows PowerShell veya terminalde:

```bash
python -m pip install -r requirements.txt
python baslat.py
```

Program bir menu acar. Ilk deneme icin `1` yazip varsayilan Mach `7.6`
degerini kullan.

## Kod yazmadan kullan

```bash
python baslat.py
```

Menuden sunlari yapabilirsin:

1. Normal sok hesapla
2. Egik sok hesapla
3. Genisleme yelpazesi hesapla
4. Bir kapsulun yay sokunu ciz
5. Dort olayi yan yana karsilastir
6. Basitlestirilmis Artemis yeniden giris senaryosunu gor
7. Mach konilerini ciz
8. Sicaklik grafigini olustur

## En basit Python ornegi

```python
from src.shock import normal_shock_pretty

print(normal_shock_pretty(7.6))
```

Temel sayilari bir sozluk olarak almak istersen:

```python
from src.shock import normal_shock

sonuc = normal_shock(7.6)
print(sonuc["pressure_ratio"])
print(sonuc["temperature_ratio"])
```

Yay sokunu hesaplayip resmetmek icin:

```python
from src.shock import bow_shock

orion = bow_shock(mach=7.6, nose_radius_meters=6.0)
print(orion.pretty())
orion.plot(show=True)
```

## Hazir deneyler

```bash
python examples/shock_comparison.py
python examples/mach_cones.py
python examples/artemis_mission.py
python examples/interactive_lab.py
```

Tum standart grafikleri `assets/` klasorune kaydetmek icin:

```bash
python -c "from src.plot import generate_all_plots; generate_all_plots()"
```

## Hangi dosyadan baslamaliyim?

| Seviyen | Baslangic noktasi |
|---|---|
| Hic bilmiyorum | `python baslat.py` |
| Kavramlari merak ediyorum | `docs/eli5_guide.md` |
| Formulleri merak ediyorum | `docs/formulas_simple.md` |
| Kodla deney yapmak istiyorum | `examples/interactive_lab.py` |
| Terimlere takildim | `docs/glossary.md` |

## Proje yapisi

```text
hypersonicshockwaves/
|-- baslat.py                 # En kolay giris noktasi
|-- src/
|   |-- shock.py              # Hesaplamalar
|   |-- plot.py               # Grafikler
|   `-- demo.py               # Etkilesimli menu
|-- examples/                 # Hazir deneyler
|-- docs/                     # Basit anlatim ve formuller
|-- tests/                    # Otomatik kontroller
`-- requirements.txt
```

## Testleri calistir

```bash
python -m unittest discover -s tests -v
```

## Onemli sinir

Bu proje egitim amaclidir. Hesaplar, ozgul isi oraninin sabit oldugu mukemmel
gaz yaklasimini kullanir. Cok yuksek sicakliklarda gercek hava ayrisir,
iyonlasir ve bu basit modelin disina cikar. Artemis grafigindeki yorunge ve isi
akisi degerleri bir egitim senaryosudur; ucus veya arac tasarimi icin
kullanilmamalidir.

## Kaynaklar

- J. D. Anderson, *Modern Compressible Flow*
- J. D. Anderson, *Hypersonic and High Temperature Gas Dynamics*
- F. S. Billig (1967), blunt-body shock-wave correlations
- NACA TN 1428, compressible-flow tables

## Lisans

MIT. Ayrintilar icin `LICENSE` dosyasina bak.
