# protospine_Figs

The figure and movie scripts of the paper, using the second-order model in
`../protospine_2nd_order`. See `../README.md` for setup and the list of
figures; each folder has its own README.

Shared code:

| File | What |
|---|---|
| `paramset.py` | The membrane parameters of Figs 1–3 and 5: k̂ 80 kT, μ0 −6.0 kcal/mol, and why |
| `landscape.py` | The energy landscape of one dome in a closed dendrite segment (both shape branches against the number of bound dimers); used by Figs 1–3 and movie 1. Its docstring lists the differences from the first submission's `prob_comp.py` and `compute_geom.py` |
| `round_data.py` | Rounds a figure's stored data to 6 significant figures, in place |

The scripts find `protospine_2nd_order` from their own location, so they can
be run from any directory.
