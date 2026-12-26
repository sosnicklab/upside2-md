import os

import numpy as np

def select_state_file(matches, protein_state, desc):
    """
    pick the file written for protein_state, since a wildcard matches every state the HXMS run produced
    """
    wanted = [m for m in matches if os.path.splitext(os.path.basename(m))[0].endswith(protein_state)]
    if not wanted:
        raise SystemExit('no {} for protein state {!r}; found {}'.format(
            desc, protein_state, sorted(os.path.basename(m) for m in matches)))
    return sorted(wanted)[0]


def normalize_se(d_norm_se):
    """
    normalize the stretched exponential data
    """
    d_norm_ses = []
    for d in d_norm_se:
        if not np.all(np.isnan(d)):
            # check whether full D Uptake was reached before final timepoint
            if np.round(np.abs(d[-1] - d[-2]), decimals=2) <= 0.01:
                # check whether full D Uptake was reached before final timepoint
                d_norms_se = np.subtract(d, d[0]) / np.subtract(np.nanmax(d), d[0]) * 100
                d_norm_ses.append(d_norms_se)

            else:
                d_norms_se = d
                d_norm_ses.append(d_norms_se)
        else:
            d_norms_se = d
            d_norm_ses.append(d_norms_se)

    return d_norm_ses
