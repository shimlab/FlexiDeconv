# How to change FlexiDeconv and make a release

This guide is written in ASD-STE100 Simplified Technical English.

## Words in this guide

| Word | Meaning |
|---|---|
| `main` | The branch that users install with `remotes::install_github("shimlab/FlexiDeconv")`. |
| Pull request (PR) | A request to merge a branch into `main`. |
| Template | The form that GitHub puts in the description of each new PR. |
| Version | The number in the `Version:` line of `DESCRIPTION`, for example `1.1.0`. |
| Tag | The version with `v` in front, for example `v1.1.0`. |
| Release | A page on GitHub for one tag. It shows the release notes. |

## 1. Version numbers

A version has three numbers: `MAJOR.MINOR.PATCH`.

| Change | Box to tick | Example |
|---|---|---|
| A change that stops old user code from working | major | `1.4.2` → `2.0.0` |
| A new function or a new argument | minor | `1.1.0` → `1.2.0` |
| A bug fix, a speed increase or a documentation change | patch | `1.1.0` → `1.1.1` |

## 2. How to make a change

1. Make a branch from `main`.
2. Do your change on the branch.
3. Push the branch to GitHub.
4. Open a PR to `main`. The template is in the description.
5. Fill in the template. See section 3.
6. Merge the PR. Use **Squash and merge**.

## 3. How to fill in the template

### Release

- Tick one box if this PR must make a release: **major**, **minor** or **patch**.
- Tick no box if this PR must not make a release.
- To use a specific version, write it after `Version override:`, for example `2.0.0`.
  The override replaces the ticked box.

### Changes

There are four headings:

- **Major changes**
- **Bug fixes**
- **Performance**
- **Documentation**

Write one bullet for each change, under the correct heading.
Leave a heading empty if it has no changes. Empty headings do not show in
the release notes.

Example:

```markdown
## Release
- [ ] major
- [x] minor
- [ ] patch

Version override:

## Major changes
- Add `runFlexiDeconvIsoform()`: the isoform-level model.

## Bug fixes
-

## Performance
- VI updates run in C++.

## Documentation
-
```

## 4. What GitHub does when you merge

The workflow `.github/workflows/release.yml` starts automatically.

1. It reads the template of the merged PR.
2. If no box is ticked and there is no override, it stops. There is no release.
3. It finds the last version from the newest tag.
4. It calculates the new version from the ticked box, or it uses the override.
5. It writes the new version in `DESCRIPTION` and pushes this change to `main`.
6. It collects the bullets from all PRs merged since the last tag.
7. It makes the tag and the release. The release notes are the bullets,
   with the PR number after each bullet.

Result for the example above:

```markdown
## Major changes
- Add `runFlexiDeconvIsoform()`: the isoform-level model. (#6)

## Performance
- VI updates run in C++. (#6)

**Full Changelog**: v1.0.1...v1.1.0
```

**Note:** Bullets from a PR with no ticked box are not lost. They go into
the next release.

## 5. How to install a specific version

Install the latest version:

```r
remotes::install_github("shimlab/FlexiDeconv")
```

Install one version. Put the tag after `@`:

```r
remotes::install_github("shimlab/FlexiDeconv@v1.1.0")
```

## 6. Rules

- Do not change the `Version:` line in `DESCRIPTION` by hand. The workflow changes it.
- Do not make tags by hand. The workflow makes them.
- Put each change in a PR. A change that is not in a PR does not show in the release notes.
