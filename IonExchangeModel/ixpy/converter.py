import pandas as pd
import numpy as np

from .paramsheets import conv_conc

min_per_day = 24 * 60
s_per_day = min_per_day * 60
_SUPPORTED_CONC_UNITS = ('meq', 'mg', 'ug', 'ng', 'mgN', 'mgC', 'eq', 'g')

def conv_iex_u(u, t, ions):
    ## Converter function to produce easier to handle DataFrames
    # converts from standard model output structure, returns time indexed DataFrame, 
    # converted to input units in concentration by column

    ix_df = pd.DataFrame(index=np.round(t/s_per_day, 6), ## rounding prevents indexing error in loop
                         columns=ions.index)

    num_compounds = len(ions.index)
    for i in range(num_compounds):
        comp_name = ions.index[i]
        row = ions.loc[comp_name]
        unit = row['units']
        if unit not in _SUPPORTED_CONC_UNITS:
            raise ValueError(f"Unsupported concentration unit {unit!r} for {comp_name!r}")

        factor, _, _ = conv_conc(
            'meq',
            unit,
            comp_name,
            comp_name,
            MW=float(row['mw']),
            val=float(row['valence']),
        )
        ix_df[comp_name] = u[0, i, -1, :] * factor
        
    ix_df[ix_df <= 0] = 1e-16 ## make negatives or 0's very small, numerical stability

    return ix_df
