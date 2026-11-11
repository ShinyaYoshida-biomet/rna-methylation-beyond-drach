import numpy as np

def upper_triangle(matrices):
    i, j = np.triu_indices(matrices.shape[-1], 1)
    return matrices[:, i, j]

def reconstruct(features, length):
    i, j = np.triu_indices(length, 1)
    result = np.zeros((len(features), length, length), dtype=features.dtype)
    result[:, i, j] = features
    result[:, j, i] = features
    return result

def validate(matrices, unpaired, length=101):
    if matrices.shape != (len(unpaired), length, length) or unpaired.shape != (len(matrices), length):
        raise ValueError('Unexpected probability dimensions')
    if not np.isfinite(matrices).all() or not np.isfinite(unpaired).all():
        raise ValueError('Nonfinite probabilities')
    if matrices.min() < -1e-6 or matrices.max() > 1+1e-6 or unpaired.min() < -1e-5 or unpaired.max() > 1+1e-5:
        raise ValueError('Probabilities outside [0,1]')
    if not np.allclose(matrices, matrices.transpose(0, 2, 1), atol=1e-7):
        raise ValueError('Asymmetric pairing matrix')
    if not np.allclose(np.diagonal(matrices, axis1=1, axis2=2), 0):
        raise ValueError('Nonzero diagonal')
    if not np.allclose(matrices.sum(axis=2) + unpaired, 1, atol=1e-5):
        raise ValueError('Pairing and unpaired probabilities do not sum to one')
    if not np.array_equal(reconstruct(upper_triangle(matrices), length), matrices):
        raise ValueError('Upper-triangle reconstruction failed')
    return {'rows': len(matrices), 'length': length, 'unique_pair_features': length*(length-1)//2,
            'max_pairing_row_sum': float(matrices.sum(axis=2).max()), 'passed': True}
