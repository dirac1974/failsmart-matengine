# Compounds that exist although the database puts them far from the hull

Written 2026-12-24. **The rule below was accepted by the owner the same day.** The list it reads is `data/made_and_stable.json`.

The queue parks compounds that the database puts more than 25 meV per atom above the hull. Three compounds with a measured gap in or next to a window were parked for this reason alone, although they have been made many times.

## Evidence

Quotes marked * were checked against the paper's text a second time. Values in brackets are the ones the screen uses.

| | SbSeI (1.74 eV, top) | BiOI (1.80 eV, top) | BiCuOSe (0.80 eV, bottom) |
|---|---|---|---|
| Database hull distance | 141 meV per atom | 44 | 91 |
| Is it stable in practice? | Yes. Melts congruently at 725 K [1]. Cells kept 89% of their efficiency after 360 h in humid air and 90% after 672 h at 85 C* [2] | Yes at room temperature: unchanged after 197 days in air [3]. Loses iodine on heating to 300 C [4] | Yes in inert gas up to 650 C; oxidises in hot air [5] |
| Measured gaps | 1.67* [2], 1.70 [6], 1.74* and 1.78* [7] | 1.93* (crystal) [8]; 1.76 to 2.0 (films) [4, 9] | 0.84* [10], about 0.8 [11] |
| Best solar cell | 4.10%, 0.47 V, 2021* [2] | about 2%* [12]; 1.8% with 0.75 V, 2017 [13] | none found |
| Main obstacle | Voltage about 1.2 V below the gap; no better cell found since 2021; grows as needles* | Carriers live 2 ns even in good crystals; its authors warn against solar use* [8] | Samples without added impurities already hold 10^18* [14] to 10^19* [10] holes per cm3, too many for a normal solar absorber |
| Our verdict | **Worth attention** | Not now | Not as a solar absorber |

The hull distance decided nothing useful here: all three are stable enough to make, and what separates them is how well they carry charge.

## Rule

A compound is not parked for its hull distance if all of these hold:

1. an opened source reports that this crystal structure was made;
2. an opened source shows that it survives at room temperature (storage in air or inert gas, or melting without decomposition);
3. no source on file shows that it exists only under pressure or falls apart on cooling.

It keeps the flag `FAR_FROM_HULL` and the database value stays visible. Critical elements still park it. The mark "experimentally known" in the database is not enough, because it also covers compounds that exist only under pressure.

**Effect today:** SbSeI, BiOI and BiCuOSe leave the parked class. Another 25 compounds are parked only for their hull distance and are marked as known; each would need its own check first. The best of those has a window probability of 0.19, so checking them is not urgent.

**What the rule does not do:** it does not say a compound is good. BiCuOSe leaves the parked class with its hole density as an open problem. The screen has no test for that yet, so each entry's main obstacle is shown beside it in the README.

**Risk:** the rule favours compounds that have been studied for a long time, because only those have such sources.

## Sources

1. Review with the phase diagram, doi 10.17308/kcmf.2019.21/1149 (relevant section read)
2. doi 10.1002/advs.202003172, PMC8061406 (full text)
3. doi 10.1002/adma.201702176 (abstract)
4. https://www.mdpi.com/2076-3417/9/16/3342 (full text)
5. doi 10.1016/j.jssc.2014.11.001 (abstract)
6. doi 10.1021/ic401086r (abstract)
7. PMC12097054, review (full text searched)
8. PMC10147687 (full text searched)
9. doi 10.1088/1361-6528/acc1df (parts)
10. PMC4837348 (full text)
11. PMC8531848 (full text)
12. PMC10388347 (full text searched)
13. arXiv 2008.08959, review (parts)
14. PMC5459214, review (full text searched)

Still wanted, closed access: 10.1016/j.jallcom.2010.06.103 (measured heat of formation of SbSeI, which could replace the doubtful hull value) and 10.1039/d0ce01332c (BiCuOSe crystals with possibly fewer holes).
