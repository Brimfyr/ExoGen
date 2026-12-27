# ADR 0011: The caps flow on a coarser grid than the ground

Status: accepted, in effect since M117 (2026-12-04), recorded 2026-12-22. Decision 3 mended the same day (F462), decision 2 on 2026-12-26 (F474). Amends ADR 0010's decision 2, which laid each cap on the finest grid.

## Context

M117 (F447) replaced the caps' plastic profile with ice that flows. The flow is solved in many implicit steps for each ice, and its cost grows faster than the number of cells. The change to ADR 0010 was not written down at the time.

## Decision

1. Each ice flows on a grid of at most 256 cells a face (GLACIER_SIA_FACE_SIZE), some 21 km on Mars, 7 km on Pluto and 39 km on Earth.
2. An ice still gathers in its own traps (ADR 0010, decisions 1, 3 and 4), read on that grid at the height and slope of the ice's own surface as it grows and flows.
3. The ice's margin is found within the coarse cell it crosses, from how the ice thins towards it, and drawn smoothly on the finest grid. The ice's surface is read there too, and the thickness is what lies between it and the ground. Thick ice hides the finer ground's shape, down to each cell's own relief, so hills at its margin stand out of it and hollows beside it hold some. Thin ice drapes that ground. Every neighbourhood of coarse cells at the ice's edge keeps the ice that flowed into it, and those within the ice share a level. Margins are drawn once, after climate, ice and sea have settled. The rounds that settle them still spread the ice up to a coarse cell too far.

## Consequences

- Measured on Mars at 1,024 cells a face, M116 against 2026-12-22: the ice covers 1.48% of the body, then 1.42%. The outlines keep their shape and the ice within is smoother. Within 14° of the poles, patches over 100 km² go from five to two in the north and from six to four in the south.
- Craters and troughs narrower than a coarse cell can lose their own ice.
- From M117 until F462 decision 3 did not hold. The ice reached every fine cell within one coarse cell of an iced one, so each cap had a skirt up to 1.6 coarse cells wide, 34 km on Mars, whose outline followed the coarse grid's squares. The user found it by eye in Mars's southern crater ice. The first version of this record said that caps met the ground at every scale. It had compared areas and counts of patches, and not looked at an outline.
- Until F474 decision 2 read the traps at the bare ground averaged to the grid. An ice then never grew worse for being tall, so the coldest hollow took all of it, and nitrogen, which should lie level, stood in slabs over 1 km high with the grid's square edges. The user found those by eye too, on Pluto.
- An ice that is a trace in the air starts as a dome over the cells cold enough for it. Until F474 each cell was in or out, so the dome's edge ran along the cells' sides, and where the ice is too cold to flow, as Mars's water is, it stayed so. The old step blurred it. The new one did not, and its rim showed as evenly spaced notches in the maps. The edge now lies within the cells, where the trap reads its limit.
- Since F474 the flow's cost grows no faster than the number of cells. The grid could be made finer at a known price.
- The Earth's glacial troughs are cut on the same grid, so none is narrower than some 40 km.
