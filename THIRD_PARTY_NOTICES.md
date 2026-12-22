# RustRCX third-party notices

Project code is covered by the [Apache License 2.0](LICENSES/Apache-2.0.txt).
Retain [NOTICE](NOTICE) and all applicable upstream notices with copies.
Dependencies and external inputs keep their own terms.

## Process profiles and checks

The [profile register](third-party/profiles.csv) ties each derived SKY130
and GF180 profile to its source roles, digests and generator. The files
in [fixtures/pdk](fixtures/pdk) contain the transformation parameters.
Their hashes identify the particular tables used. Confirm permission for
those tables and any prepared technology inputs before distributing them
in a package.

Magic, KLayout parasitic extraction and OpenRCX are external tools.
The [benchmark results](benchmarks/results.json) have a documentation
mirror. Preserve their input and accuracy qualifications when citing them.
