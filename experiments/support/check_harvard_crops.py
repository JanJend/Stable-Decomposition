"""Run with: python -m experiments.support.check_harvard_crops."""

import numpy as np



def main():
    from ..data.generate_data import select_kde_bandwidth, with_codensity
    from ..data.generate_harvard_crops import SIZES, bandwidth_grid, crop_order

    assert SIZES == [20 * 2 ** power for power in range(14)]
    points = np.array([[-2, 0], [0, 2], [0, 0], [2, 0], [0, -2], [1, 1]])
    center, order, radii = crop_order(points)
    assert np.array_equal(center, [0, 0])
    assert order.tolist() == [2, 5, 0, 4, 1, 3], "Distance ties must be deterministic"
    assert np.all(np.diff(radii) >= 0)
    assert np.array_equal(points[order[:4]][:2], points[order[:2]])

    points = np.random.default_rng(42).normal(size=(30, 2))
    grid = np.geomspace(0.1, 2, 13)
    # Independent Gaussian sums exclude the diagonal and include h^-dimension.
    distances = np.sum((points[:, None] - points[None, :]) ** 2, axis=2)
    np.fill_diagonal(distances, np.inf)
    scores = [np.log(np.exp(-distances / (2 * h*h)).sum(axis=1)
                     / ((len(points)-1) * 2*np.pi*h*h)).mean() for h in grid]
    width, score = select_kde_bandwidth(points, grid)
    assert width == grid[np.argmax(scores)]
    assert np.isclose(score, max(scores), rtol=0, atol=1e-12)
    assert np.allclose(bandwidth_grid(points * 7 + 100), bandwidth_grid(points) * 7)
    assert select_kde_bandwidth(points * 7 + 100, grid * 7)[0] == width * 7
    a = with_codensity(points, width, log_density=True, normalize_coordinates=False)[0]
    b = with_codensity(points * 7 + 100, width * 7, log_density=True, normalize_coordinates=False)[0]
    assert np.allclose(a[:, -1], b[:, -1]), "Coordinate units must not change codensity"
    print("PASS: nested spatial crops, deterministic boundary ties, 2D LOO KDE and coordinate-unit invariance")


if __name__ == "__main__":
    main()
