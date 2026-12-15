"""Prepare and run the campaign locally."""

import sys
sys.dont_write_bytecode = True

import settings
from iongrid import Grid
from iongrid.grid import _coordinates, _key

WORKERS = 4
SELECT = "ready"  # Use "failed" to retry failed simulations.
TIMEOUT = None

if (settings.ROOT / "manifest.csv").is_file():
    grid = Grid.open(settings.ROOT)
    # Every existing point must still be defined by settings.py (nested Sobol stages), otherwise bounds, seeds or versions changed and nothing is added:
    existing = {_key(_coordinates(row)) for row in grid._read()}
    wanted = {_key({k: float(v) or 0.0 for k, v in row.items()}) for row in settings.PARAMS}
    if not existing <= wanted:
        raise SystemExit(f"{len(existing - wanted)} existing points are not in settings.py: bounds, seeds or "
                         "versions changed since the campaign was created. Nothing was added.")
    grid.extend(settings.PARAMS, sed=settings.SED)   # adds only the new points
else:
    grid = Grid.create(settings.ROOT,
                       engine=settings.ENGINE,
                       template=settings.TEMPLATE,
                       params=settings.PARAMS,
                       sed=settings.SED)

print(
    grid.run(
        workers=WORKERS,
        select=SELECT,
        executable=settings.EXECUTABLE,
        timeout=TIMEOUT,
        )
    )

for point, error in grid.collect().items():
    print(f"{point}: {error}")
print(grid.status())
