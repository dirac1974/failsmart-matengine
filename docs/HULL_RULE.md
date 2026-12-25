# The hull rule

**Status: the repaired value is shown and can let a compound in. It does not rank, park or reject.** Full use (`ADOPT_REPAIRED_HULL = True` in `failsmart_matengine/hull_repair.py`) is proposed and not adopted, because the side check against formation enthalpies failed the rule fixed for it in advance (see "Evidence against measurements"). The owner decides.

## Rule

- **Entry:** a compound enters the screen if its distance from the PBE convex hull is at most 50 meV per atom on the database's value or on the repaired one.
- **Ranking, parking, scorecards:** the database's value. A compound that enters on the repaired value alone is therefore parked, with both values shown, unless it is on the list of compounds shown to exist and survive ([rule](MADE_BUT_PARKED.md)).

Materials Project (version 2026.09.28) adds a fitted energy correction per anion. In a compound with two or more anions it usually applies only the one for the most electronegative element. BiBrO has the oxide correction but not the bromine one, and looks 56 meV per atom unstable; with it the distance is 0.

For F, Cl, Br, I, N, Se, Te and Sb: if the stored average oxidation state is -1 or lower and no correction for the element is present, the published MP2020 value is added. Nothing is removed, and a correction that is present is never added again. Competing phases get the same treatment. This changes 478 of 7,779 records.

The database's own hull column mixes PBE and meta-GGA energies, so it cannot be patched entry by entry. The hull is rebuilt from the PBE records in `data/mp_pbe_energy_records.json.gz`.

## When the hull cannot be verified

An entry is marked `NOT_VERIFIED` if it has no PBE record, an element of its system has no record, a record in its system carries an unknown correction, or the hull without repair does not reproduce the stored PBE hull within 1 meV.

- Database value at or below 50: it stays in the screen on that value, marked. Two candidates are in this state (Bi3IO4 mp-2755713 and Bi3ClO4 mp-2756056, which have meta-GGA records only).
- Database value above 50: it is held on a list, neither admitted nor rejected.

## Metals run with and without Hubbard U

CaFeSO is stored with a Hubbard U, its competitor FeS without. The distance then rests on a fitted offset per iron atom, and the anion repair does not touch that. Such entries carry the metal in `mixes_gga_and_gga_u`; treat their distance as undecided.

## Database refresh

The query asks for database distances up to 700 meV; the 50 meV test is applied as above. A refresh writes nothing if one of 63 listed made compounds moves by more than 0.1 meV, or if an energy record has vanished. `accept_hull_changes=True` overrides this after a look at the changes. Used on the live service on 2026-12-24: 162 to 228 compounds, no stored value changed, the 63 compounds did not move. Records of element sets that a refresh does not ask for are kept, because the checks below use them.

Check the committed files: `python -m failsmart_matengine.hull_repair`

## Evidence against measurements

Measured values: NBS tables (NIST, doi:10.18434/M32124), crystalline compounds. Ten compounds have a restored correction and a value; seven were on a list fixed before the search. All seven are chlorides.

| Test | Compounds | Median error before | After |
|---|---|---|---|
| Formation from the elements (planned) | 7 on the list | 121 meV per atom | **191**, 6 of 7 worse |
| Formation from the elements | all 10 | 132 | 132 |
| Reaction from competing compounds (chosen after the first test failed) | 7 on the list | 207 | 21, 5 of 7 better |
| Same reaction test | all 10 | 172 | 38 |

The first test includes the error of the pure metals (Bi2O3 alone is 452 meV per atom off). A hull distance does not, because the elements cancel. That is a good reason to prefer the second test, but it was chosen afterwards and one of its results (BiClO) was known beforehand.

Not supported: nitride halides (Ba2NCl and Ba2NBr get worse in the reaction test) and FeClO (error 71 before, -133 after). Not tested by any measurement: restored corrections for bromine or iodine in oxides. The chlorine result says nothing about them.

### Selenium: one compound, two answers

Heat of formation of BiSeI: -102.7 +/- 2.8 kJ/mol (doi:10.17308/kcmf.2026.28/13590, open access; it quotes -102.4 +/- 2.5 from an earlier study). The database has the iodine correction for BiSeI and lacks the one for selenium. Values in kJ/mol of BiSeI:

| Test | Measured | Database | Selenium correction restored |
|---|---|---|---|
| From Bi2Se3 and BiI3 (what a hull compares) | -6 | +49 | +4 |
| From Bi, Se and BiI3 | -53 | -58 | -104 |

The first row supports the repair, the second speaks against it, as with the chlorides. Bi2Se3 (-140.2) and BiI3 (-150.6) are from Kubaschewski's Materials Thermochemistry, as listed in the Materials Project's experimental data.

BiSI has both corrections in the database and serves as a comparison. From the elements and BiI3 it comes out 31 kJ/mol too stable. From Bi2S3 and BiI3 the calculation gives +1; the measured value is -4 or -24, because the tables disagree on Bi2S3 (-201.7 in the same source, -143.1 in the NBS tables).

One compound does not settle the rule. Its status is unchanged.

## Limits

- This corrects an omission. It does not find more good absorbers.
- Against a higher limit applied only to the affected compounds, the rule does not sort made from theoretical compounds measurably better.
- Compounds with empty oxidation states get no repair.
- A hull is only as complete as the database. If a competing compound is missing, the distance is too low, and the entry is still marked verified.
