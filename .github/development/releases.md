# Release maintenance

Use this checklist when preparing a release. Keep release notes about changes
that users can observe; retain investigation evidence in these development notes.

## Metadata and native version

- Update `Version` in [DESCRIPTION](../../DESCRIPTION) and the compiled version
  in [src/version.cpp](../../src/version.cpp) together. The load-time version
  check depends on these values agreeing.
- Regenerate the cpp11 wrappers with `cpp11::cpp_register()` when a registered
  native function's interface changes. A version-string update alone does not
  require wrapper regeneration.
- Review [inst/CITATION](../../inst/CITATION). It reads the package title and
  version from `meta`; its year is currently `2023` and must be updated to the
  release year for the next release.
- Check that the citation author, package URL, title, and version describe the
  release being prepared.

The load-time check compares version strings. It cannot distinguish binaries
built from different commits that share the same version, so use a clean build
when validating development changes.

## Release notes

- Keep [NEWS.md](../../NEWS.md) and [inst/NEWS.Rd](../../inst/NEWS.Rd) aligned on
  versions and changes. Record release dates only in `inst/NEWS.Rd`.
- Keep the upcoming section marked unreleased until its release date is known.
- Describe concrete fixes, new behavior, and relevant performance changes.
  Group longer sections by topic; avoid categories containing only empty prose.
- Preserve the release status of retained submission/development sections.
- Confirm historical statements against the corresponding source revisions
  before adding or expanding them.

## Validation

Follow [testing.md](testing.md) to build a source archive and install it into a
fresh temporary library. Validate that installation, rather than an older copy
already available in the default R library.

1. Load the newly installed package in a fresh R process and confirm the package
   path and version. Loading also exercises the native/R version check.
2. Run the complete test suite against that installation.
3. Run `R CMD check --as-cran` on the source archive and review its result.
4. Inspect the installed citation and NEWS, including the rendered BibTeX:

   ```r
   citation("RcppBigIntAlgos")
   toBibtex(citation("RcppBigIntAlgos"))
   news(package = "RcppBigIntAlgos")
   ```

Record the tested source revision, local changes, environment, and check result.
Review the hosted CI matrix before release; local checks cover only the local
environment.

## Reconstructing historical NEWS

Use the [date-based source map](news-history.md), which combines NEWS release
dates, DESCRIPTION versions, release-preparation commits, and nearby diffs.
Tags provide supporting evidence where available. The map records eleven
public-release boundaries, three selected development/submission checkpoints,
and the source evidence used to reconstruct NEWS.

Inspect the diff between each agreed checkpoint, then account for the full
interval between consecutive public releases. Retain the selected submission
sections, and explicitly carry their changes forward into the next public
release. Consolidate other unreleased milestones into the next selected
version while preserving their provenance in the development history.
