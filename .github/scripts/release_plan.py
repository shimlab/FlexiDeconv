"""Read the PR template of a merged PR and plan the release.

Writes release-notes.md and sets two step outputs:
release (true/false) and version (for example 1.2.0).
"""
import json
import os
import re
import subprocess

HEADINGS = ["Major changes", "Bug fixes", "Performance", "Documentation"]


def run(*args):
    return subprocess.run(args, check=True, capture_output=True, text=True).stdout.strip()


def set_output(name, value):
    with open(os.environ["GITHUB_OUTPUT"], "a") as f:
        f.write(f"{name}={value}\n")


def strip_comments(text):
    return re.sub(r"<!--.*?-->", "", text or "", flags=re.S)


pr_number = int(os.environ["PR_NUMBER"])
body = strip_comments(os.environ.get("PR_BODY"))

# Release type: the version override, or else the ticked box
override = re.search(r"^Version override:[ \t]*(\d+\.\d+\.\d+)", body, flags=re.M)
ticked = {m.lower() for m in re.findall(r"^\s*-\s*\[[xX]\]\s*(major|minor|patch)\b",
                                        body, flags=re.M | re.I)}
if not override and not ticked:
    print("No box ticked and no version override: no release.")
    set_output("release", "false")
    raise SystemExit

# Last version: the newest vX.Y.Z tag, or else DESCRIPTION
tags = [t for t in run("git", "tag", "--list", "v*", "--sort=-v:refname").split()
        if re.fullmatch(r"v\d+\.\d+\.\d+", t)]
last_tag = tags[0] if tags else None
if last_tag:
    last = last_tag[1:]
else:
    with open("DESCRIPTION") as f:
        last = re.search(r"^Version:\s*(\S+)", f.read(), flags=re.M).group(1)
major, minor, patch = (int(x) for x in last.split(".")[:3])

if override:
    version = override.group(1)
elif "major" in ticked:
    version = f"{major + 1}.0.0"
elif "minor" in ticked:
    version = f"{major}.{minor + 1}.0"
else:
    version = f"{major}.{minor}.{patch + 1}"
print(f"Last version {last}, new version {version}")

# Release notes: the filled-in bullets of every PR merged since the last tag
bodies = {pr_number: body}
if last_tag:
    since = run("git", "log", "-1", "--format=%cI", last_tag)
    merged = json.loads(run("gh", "pr", "list", "--base", "main", "--state", "merged",
                            "--search", f"merged:>{since}", "--json", "number,body",
                            "--limit", "200"))
    for pr in merged:
        bodies.setdefault(pr["number"], strip_comments(pr["body"]))

notes = {h: [] for h in HEADINGS}
headings_lower = {h.lower(): h for h in HEADINGS}
for number in sorted(bodies):
    section = None
    for line in bodies[number].splitlines():
        heading = re.match(r"^#{2,3}\s+(.*?)\s*$", line)
        if heading:
            section = headings_lower.get(heading.group(1).lower())
            continue
        bullet = re.match(r"^\s*[-*]\s+(.*\S)\s*$", line)
        if section and bullet:
            notes[section].append(f"- {bullet.group(1)} (#{number})")

lines = []
for h in HEADINGS:
    if notes[h]:
        lines += [f"## {h}", *notes[h], ""]
if last_tag:
    repo = os.environ["GITHUB_REPOSITORY"]
    lines.append(f"**Full Changelog**: https://github.com/{repo}/compare/{last_tag}...v{version}")
with open("release-notes.md", "w") as f:
    f.write("\n".join(lines) + "\n")
print(open("release-notes.md").read())

set_output("release", "true")
set_output("version", version)
