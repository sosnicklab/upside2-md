import numpy as np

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
