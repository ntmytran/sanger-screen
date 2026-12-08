# Putting this on GitHub

Run these in Terminal (macOS) or PowerShell (Windows), inside the folder.

**1. Create the repository on github.com** — green **New** button,
name it `sanger-screen`, leave it empty (no README, no .gitignore).

**2. Push this folder into it:**

```
git init
git add .
git commit -m "Sanger clone screening tool for CRISPR knock-in and knock-out lines"
git branch -M main
git remote add origin https://github.com/ntmytran/sanger-screen.git
git push -u origin main
```

If you have the GitHub CLI (`gh`) installed and signed in, steps 1 and 2 are:

```
git init && git add . && git commit -m "Initial commit"
gh repo create sanger-screen --public --source=. --push
```

**3. Tell colleagues to use the green Code → Download ZIP button**, then
follow the Quick start in README.md. They do not need git or GitHub accounts.

## When you change the tool

```
git add -A
git commit -m "what changed"
git push
```

Colleagues get the update by downloading the ZIP again. If you would rather
they pull updates, have them run `git clone` once instead of downloading, then
`git pull` afterwards.

## What the tests do

`.github/workflows/test.yml` runs `tests/test_screen.py` on every push:
it builds synthetic clones of known genotype (wild type, heterozygous and
homozygous knock-in, frameshift and in-frame deletions, off-target
substitution, reverse-orientation read) and fails the build if any of them is
called wrongly. A green tick on GitHub means the genotyping logic still works.
