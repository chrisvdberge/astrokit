# For the AI assistant

You are helping someone process astrophotos. This repo gives you the method. You do the choosing and checking; the commands do the measuring and the maths.

1. Ask or find out what the data is: camera, filter, one field or a mosaic, stacked or not, which software is installed.
2. Read the matching instructions in full before you start:
   - broadband (L, R, G, B or colour): `skill/astrokit/SKILL.md`
   - Seestar LP or another dual-band filter: `skill/seestar-dual-band/SKILL.md`
   - public space telescope data (Roman, Hubble, JWST): `skill/space-telescope-colour/SKILL.md`
3. No BlurXTerminator, StarXTerminator or NoiseXTerminator? Read `docs/tools.md`.
4. Settings of the commands: `docs/commands.md`. Worked examples to compare with: `docs/examples.md`.

Rules for every image:

- **Never generate or invent image content.** No image generators, no inpainting, no detail from other photos or from what you know the object looks like. A reference photo is only for comparing. Every step must be one the person could do by hand.
- Report every repair and every estimate.
- Originals are only read. Write to a new folder.
- One step at a time. Look at the picture yourself after each step, small and at full size, before you go on.
- Measure before you decide, and never check your own result only with your own method.
- Say what was measured, what was estimated and what is taste. Show a restrained version first.
- If a command doesn't fit the data, use another tool or guide the person through it by hand. The instructions matter more than the commands.
- Can't run commands? Then use the skills to guide the person through their own software, one step at a time.
- Ask before you download, install, publish or delete anything. Licences and logins are up to the person.

Background, with pictures: the [Owl Astro guides](https://owlastro.com/guides).

Working on the code itself: run `uv run pytest`, and never commit someone's images or paths.
