# ChemDraw input contract

## Molecular graphs

`draw` takes one reviewed SMILES, an optional `--title`, and a new `--out` directory. Names, drawings, and other file formats must first be resolved to a supported graph. Preserve bond order, connected components, charge, isotope, tetrahedral stereo, and E/Z stereo. The graph check compares canonical isomeric graphs and covers ordinary organic graphs and disconnected fragments. This exchange rejects CXSMILES annotations and enhanced stereo groups, atom maps, wildcard and query atoms, coordination bonds, substance groups, and unsupported bond or stereo types. Explain the specific limitation if the requested representation falls outside the exchange.

## TLC observations

The root object accepts optional `title` and `source`, and requires a nonempty ordered `lanes` array. A `source` supplies `kind` (`photo`, `description`, or `measurements`) and an optional `path` for provenance. Each lane has a nonempty `label` and an ordered `spots` array, which may be empty. Text fields are single-line strings. Use one of these spot forms:

- **Supplied measurement** with numeric `rf` from 0 through 1.
- **Projected measurement** with `baseline`, `front`, and `center`, each an `[x, y]` pair in the same coordinate system. The projection is `dot(center − baseline, front − baseline) / dot(front − baseline, front − baseline)`. A zero-length axis or projection outside 0 through 1 requires review of the observations.
- **Qualitative location** with `layout_fraction` from 0 through 1 and a descriptive `note`. Supply any partial coordinates that were observed. The native spot uses the fraction to set the drawing position and hides the Rf label. The table records an empty CSV Rf or JSON `null`. A measured Rf of zero remains numeric.

Each spot can supply `width_pt`, `height_pt`, `tail_pt`, `style`, `uncertainty`, and `note`. Default dimensions are 8, 5 and 0 points. Width and height must be positive and tail must be nonnegative. Styles are `filled` and `outline`. Use size, style and notes to convey reviewed observations. Avoid inferring compound identity, abundance, or a precise location from spot darkness alone. Use a common coordinate basis within each projected spot and describe the basis and measurement limitations in the observations or accompanying summary.

```json
{
  "title": "Reference plate",
  "source": {"kind": "measurements"},
  "lanes": [
    {"label": "Standard", "spots": [{"rf": 0.35}]},
    {"label": "Sample", "spots": [
      {"baseline": [60, 200], "front": [60, 40], "center": [60, 120], "uncertainty": "Diffuse center"},
      {"layout_fraction": 0.7, "style": "outline", "note": "Faint upper trace"}
    ]}
  ]
}
```
