# ADR 0011: The caps flow on a coarser grid than the ground

Status: accepted, in effect since M117 (2026-12-04), recorded 2026-12-22. Amends ADR 0010's decision 2, which laid each cap on the finest grid.

## Context

M117 (F447) replaced the caps' plastic profile with ice that flows. The flow is solved in many implicit steps for each ice, and its cost grows faster than the number of cells. The change to ADR 0010 was not written down at the time.

## Decision

1. Each ice flows on a grid of at most 256 cells a face (GLACIER_SIA_FACE_SIZE), some 21 km on Mars, 7 km on Pluto and 39 km on Earth.
2. An ice still gathers in its own traps (ADR 0010, decisions 1, 3 and 4), read on that grid from the shape of the ground averaged to it.
3. The surface of the flowing ice is then read smoothly on the finest grid, and the thickness is what lies between it and the ground there. A cap still meets the ground at every scale the ground resolves.

## Consequences

- Measured on Mars at 1,024 cells a face, M116 against 2026-12-22: the ice covers 1.48% of the body, then 1.42%. The outlines keep their shape and the ice within is smoother. Within 14° of the poles, patches over 100 km² go from five to two in the north and from six to four in the south.
- Craters and troughs narrower than a coarse cell can lose their own ice.
- The Earth's glacial troughs are cut on the same grid, so none is narrower than some 40 km.
