# Bibliography verification -- refs.bib

Date: 2026-08-25. Sources: Crossref REST API, arXiv abstract pages, publisher pages.

## Resolved (changed)

| key | action | verified source data |
|---|---|---|
| `bennett1915` | dropped `note = {to verify}`, added DOI | A. A. Bennett, Ann. of Math. (2) **17** (1915), no. 2 (Dec.), 74--75; DOI `10.2307/2007124`. Crossref title has a typo ("Thrid"); ours is the correct spelling. |
| `krull1948` | added `number = {6}`, DOI, and a Part II note | Math. Nachr. **1** (1948), no. 6, 365--376; DOI `10.1002/mana.19480010607`. Part II: Math. Nachr. **2** (1949), no. 5, 251--262; DOI `10.1002/mana.19490020503`. |
| `goodstein1947` | added DOI | `10.2307/2266486` (JSL **12** (1947), no. 4, 123--129). |
| `kouznetsov2009` | added DOI | `10.1090/S0025-5718-09-02188-7` (Math. Comp. **78** (2009), no. 267, 1647--1670). |
| `paulsen2017` | added DOI | `10.1007/s10444-017-9524-1` (Adv. Comput. Math. **43** (2017), no. 6, 1261--1282). |
| `hooshmand2006` | added DOI | `10.1080/10652460500422247` (ITSF **17** (2006), no. 8, 549--558). |
| `dudko2013fatou` | added DOI | **`10.1016/j.crma.2013.12.005`**, *not* the expected `10.1016/j.crma.2014.02.002`. C. R. Math. **352** (2014), no. 3, 255--261. |
| `bashirov2008` | corrected 2nd author | Published name is *Emine Misirli Kurpinar*, not *Emine Misirli*. |

`krull1949` was **not** added: `grep` over `sections/*.tex` shows `krull1948` cited at
`sections/open.tex:53` and `sections/selection.tex:121`; Part II is cited nowhere, so it is
recorded in the `note` field of the single entry as instructed.

## DOI resolution check

All 22 DOIs now in the file were resolved through the Crossref work endpoint
(`api.crossref.org/works/<doi>`), which returned registered metadata for every one.
A plain `HEAD https://doi.org/<doi>` gives 403 for five of them
(`10.1155/2016/4356371`, `10.1080/17476930701589563`, `10.1090/TRAN/6911`,
`10.1103/PhysRevE.66.056125`, `10.1145/3372885.3373824`) -- these are publisher
bot blocks (Hindawi/Wiley, T&F, AMS, APS, ACM), not bad DOIs; each is registered
and its Crossref metadata matches the entry.

## Non-DOI entries checked

* `urban2015` -- arXiv:1503.05724, Urban & van der Smagt, 2015: title/authors/year confirmed.
* `marichal2022` -- arXiv:2207.12694, Marichal & Zenaidi, 2022: confirmed.
* `dudko2013fatou` / `dudko2013ev` -- arXiv:1307.8093 and arXiv:1307.8095: both confirmed;
  1307.8093 lists the C. R. Math. journal reference, 1307.8095 lists none (still a preprint).

## Not confirmed / notes for the author

Nothing is left carrying `note = {to verify}`. Two cosmetic observations, deliberately
left unchanged:

1. `marichal2022` has since appeared in Aequationes Math. (2024); the entry still cites
   the arXiv preprint. Upgrade only if the section text refers to the published version.
2. `mezo2017` uses `10.1090/TRAN/6911`; the AMS canonical casing is `10.1090/tran/6911`.
   DOIs are case-insensitive, so this resolves either way.

## Build

`pdflatex` + `bibtex` (TinyTeX / TeX Live 2026, style `amsplain.bst`) run clean:
`main.bbl` regenerates with no BibTeX warnings or errors.
