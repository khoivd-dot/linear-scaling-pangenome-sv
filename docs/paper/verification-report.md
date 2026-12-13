# Verification report

Date: 2026-12-13. Status: **NOT READY** for submission. Ready for the authors' review of claim, framing and venue.

| Check | Result |
|---|---|
| Every Results/Discussion number matches a ledger value | Pass: `check_numbers.py` leaves only parameters, coordinates, years, the cited "460 haplotypes" and rounded or rescaled ledger values (listed in `paper-ledger.md`) |
| Data file hashes | Recorded by the three ledger scripts at each run; no file changed during drafting |
| Tables generated from the ledger | Pass: `ledger/tables.py` |
| Citations: identity verified (title, first author, year, venue) | 36 verified, 8 software entries; HPRC2 first author corrected to Lucas JK; haploblocks.org not cited as a reference; impg companion paper not found |
| Citations: support checked | Partial. Most entries checked per abstract or metadata only; HPRC2 main text and methods read 2026-12-11; dipcall paper does not name dipcall (cited per the dipcall README) |
| Placeholders | 12 `[MISSING]` items: affiliations, SD-definition citation, stdpopsim citation, path-walk method details, archived release DOI, AI-use wording, competing interests, funding, contributions, acknowledgements, Additional file 1, Figure 2c test-1 panel |
| Venue compliance | Not checked: author instructions unreachable from the build environment |
| Rendered pages viewed | Not yet (Markdown only; no PDF built) |
| Hidden text | None (Markdown source) |
| Declarations from authors | Not yet: AI-use statement is a draft for the authors to confirm |
