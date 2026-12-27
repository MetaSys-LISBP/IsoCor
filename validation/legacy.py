import json
from isocor import MetaboliteCorrectorFactory

results = []
for formula in ["C2H5NO2", "C6H12O6", "C3H7NO2", "C5H9NO4"]:
    for resolution in [None, 60000, 240000]:
        for na in [True, False]:
            c = MetaboliteCorrectorFactory(
                formula,
                tracer="13C",
                correct_NA_tracer=na,
                **(
                    dict(charge=1, resolution=resolution, mz_of_resolution=200)
                    if resolution
                    else {}
                )
            )
            A = c.compute_correction_matrix()
            y = list(range(len(A), 0, -1))
            x, f, r, m = c.correct(y)
            results.append(
                [
                    formula,
                    resolution,
                    na,
                    A.tolist(),
                    list(x),
                    list(f),
                    list(r),
                    float(m),
                ]
            )
print(json.dumps(results, indent=2))
