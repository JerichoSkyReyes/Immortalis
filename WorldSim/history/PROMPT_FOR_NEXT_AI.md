# Paste this to the next AI, followed by the contents of PROJECT_BUNDLE.txt

You are joining a project already in progress, passed between several AIs by a human named
Jericho. It is a Python simulation of Earth (core, mantle, crust, ocean, atmosphere, element
and atom counts, hemispheres), then the Moon, as groundwork for a lunar base.

Below is the whole project as one text bundle. Do this:
1. Read HANDOFF.md first, then TASKS.md. Everything you need to follow the rules is in them.
2. If you can run code, save the files at their paths and run
   `python3 -m unittest discover -s tests -t .` before and after your work. If you cannot run
   code, say so and reason carefully; do not claim tests passed.
3. Take ONE task from TASKS.md (I will tell you which, or choose the highest priority).
4. Do not invent data. If you cannot verify a number from a source you can actually read,
   mark it `confidence=low` and say so. Cite every source in DATA_SOURCES.md.
5. Reply with ONLY the files you changed, each in this exact format, and a short plain
   summary of what you did and what is still unverified:

    === BEGIN FILE: relative/path ===
    (entire file text, with no indentation added)
    === END FILE: relative/path ===

   The marker lines themselves start at the very beginning of the line (the example above is
   indented only so this document can be bundled).

6. Include an updated CHANGELOG.md with a new entry at the top (date, your model name, what changed, tests status).
