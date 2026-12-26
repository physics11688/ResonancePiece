"""Modal fit of a 3D pulse response: input impedance Z = P/U at the source plane and
microphone transfer H = P_mic/U, with shared complex poles (vector fitting).

The 3D run must be an acoustic `pulse` run (linear). Both P and U are multiplied by
exp(-t/tau) before the FFT, so the ratio equals the Laplace transform at s + 1/tau; the fitted
poles are shifted back by +1/tau (exact for a linear system up to the e^{-T/tau} truncation).
Output: JSON with poles (rad/s, Im > 0; the conjugates are implied), residues of Z and H, the
feedthrough terms, the fitting band and the relative fit errors. Used by `trumpetforge-solver
modal`. A modal model is linear acoustics: no nonlinear propagation, no lip/bore change.

References: Gustavsen & Semlyen (1999), IEEE Trans. Power Delivery 14(3), 1052-1061 (vector
fitting); Silva et al. (2014), Acta Acustica 100, 490-505 (modal formalism for brass/reed
self-oscillation, used here only as a method reference).
"""
import argparse, csv, json, math, pathlib, sys
import numpy as np


def load(csv_path):
    rows = list(csv.DictReader(open(csv_path)))
    col = lambda k: np.array([float(r[k]) for r in rows])
    t = col("time_s")
    return t, col("mouthpiece_pa"), col("flow_m3_s"), col("mic_pa")


def spectra(t, p, u, mic, tau, fmin, fmax, df):
    dt = t[1] - t[0]
    w = np.exp(-t / tau)
    n = 1 << int(math.ceil(math.log2(max(len(t), int(1 / (df * dt))))))
    f = np.fft.rfftfreq(n, dt)
    U = np.fft.rfft(u * w, n)
    keep = (f >= fmin) & (f <= fmax)
    return f[keep], np.fft.rfft(p * w, n)[keep] / U[keep], np.fft.rfft(mic * w, n)[keep] / U[keep]


def basis(s, poles):
    """Real-coefficient basis for conjugate pole pairs: columns (phi1, phi2) per pair."""
    a = poles[None, :]
    g1 = 1 / (s[:, None] - a) + 1 / (s[:, None] - np.conj(a))
    g2 = 1j / (s[:, None] - a) - 1j / (s[:, None] - np.conj(a))
    out = np.empty((len(s), 2 * len(poles)), complex)
    out[:, 0::2] = g1; out[:, 1::2] = g2
    return out


def ri(m):
    return np.vstack([m.real, m.imag])


def relocate(s, responses, weights, poles):
    """One vector-fitting pole relocation shared by all responses."""
    phi = basis(s, poles)
    n2 = phi.shape[1]
    blocks, rhs = [], []
    nresp = len(responses)
    for i, (f, wt) in enumerate(zip(responses, weights)):
        row = np.zeros((len(s), nresp * (n2 + 1) + n2), complex)
        row[:, i * (n2 + 1): i * (n2 + 1) + n2] = phi * wt[:, None]
        row[:, i * (n2 + 1) + n2] = wt
        row[:, nresp * (n2 + 1):] = -(f * wt)[:, None] * phi
        blocks.append(ri(row)); rhs.append(np.concatenate([(f * wt).real, (f * wt).imag]))
    A = np.vstack(blocks); b = np.concatenate(rhs)
    scale = np.linalg.norm(A, axis=0); scale[scale == 0] = 1
    x = np.linalg.lstsq(A / scale, b, rcond=None)[0] / scale
    ct = x[nresp * (n2 + 1):]
    # Zeros of sigma: eig(A - b c^T) in the real block form.
    N = len(poles)
    M = np.zeros((2 * N, 2 * N))
    for k, a in enumerate(poles):
        M[2 * k:2 * k + 2, 2 * k:2 * k + 2] = [[a.real, a.imag], [-a.imag, a.real]]
    B = np.zeros(2 * N); B[0::2] = 2
    z = np.linalg.eigvals(M - np.outer(B, ct))
    z = z[z.imag > 0]
    z = np.where(z.real > 0, -z.real + 1j * z.imag, z)  # enforce stability
    if len(z) < N:  # a pair became real: re-seed it
        extra = poles[np.argsort(-np.abs(poles))][: N - len(z)]
        z = np.concatenate([z, extra])
    return np.sort_complex(z[:N])


def residues(s, f, wt, poles):
    phi = basis(s, poles)
    A = ri(np.hstack([phi, np.ones((len(s), 1))]) * wt[:, None])
    b = np.concatenate([(f * wt).real, (f * wt).imag])
    x = np.linalg.lstsq(A, b, rcond=None)[0]
    c = x[:-1]
    return c[0::2] + 1j * c[1::2], x[-1]


def evaluate(s, poles, res, d):
    return (res[None, :] / (s[:, None] - poles[None, :]) + np.conj(res)[None, :] / (s[:, None] - np.conj(poles)[None, :])).sum(1) + d


def fit(csv_path, pairs=36, fmin=30., fmax=6000., tau=None, iters=12):
    t, p, u, mic = load(csv_path)
    tau = tau or (t[-1] - t[0]) / 5
    f, Z, H = spectra(t, p, u, mic, tau, fmin, fmax, 1.0)
    # Fit on a decimated grid (about 2 Hz), weights relative to magnitude for both responses.
    step = max(1, len(f) // 3000)
    f, Z, H = f[::step], Z[::step], H[::step]
    s = 2j * np.pi * f
    wz, wh = 1 / np.abs(Z), 1 / np.abs(H)
    w0 = 2 * np.pi * np.linspace(fmin, fmax, pairs)
    poles = -w0 / 100 + 1j * w0
    for _ in range(iters):
        poles = relocate(s, [Z, H], [wz, wh], poles)
    rz, dz = residues(s, Z, wz, poles)
    rh, dh = residues(s, H, wh, poles)
    ez = float(np.linalg.norm((evaluate(s, poles, rz, dz) - Z) * wz) / np.sqrt(len(s)))
    eh = float(np.linalg.norm((evaluate(s, poles, rh, dh) - H) * wh) / np.sqrt(len(s)))
    shifted = poles + 1 / tau  # undo the exponential window
    # Drop pairs whose true damping would be below 1e-3 of their frequency (Q > 500): with the
    # window removed they would ring for seconds; they are fitting artefacts, not resonances.
    keep = shifted.real < -1e-3 * np.abs(shifted.imag)
    unstable = int(np.sum(~keep))
    if unstable:
        poles, shifted = poles[keep], shifted[keep]
        rz, dz = residues(s, Z, wz, poles)
        rh, dh = residues(s, H, wh, poles)
        ez = float(np.linalg.norm((evaluate(s, poles, rz, dz) - Z) * wz) / np.sqrt(len(s)))
        eh = float(np.linalg.norm((evaluate(s, poles, rh, dh) - H) * wh) / np.sqrt(len(s)))
    return {"source": str(csv_path), "tau_s": tau, "band_hz": [fmin, fmax], "pairs": pairs,
            "rel_rms_error_z": ez, "rel_rms_error_h": eh, "dropped_pairs": unstable,
            "poles": [[float(a.real), float(a.imag)] for a in shifted],
            "res_z": [[float(r.real), float(r.imag)] for r in rz], "d_z": float(dz),
            "res_h": [[float(r.real), float(r.imag)] for r in rh], "d_h": float(dh)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pulse_csv"); ap.add_argument("out_json")
    ap.add_argument("--pairs", type=int, default=36)
    ap.add_argument("--fmin", type=float, default=30.); ap.add_argument("--fmax", type=float, default=6000.)
    a = ap.parse_args()
    m = fit(a.pulse_csv, a.pairs, a.fmin, a.fmax)
    pathlib.Path(a.out_json).write_text(json.dumps(m, indent=1))
    write_modes(m, pathlib.Path(a.out_json).with_suffix(".modes"))
    print(json.dumps({k: m[k] for k in ("rel_rms_error_z", "rel_rms_error_h", "dropped_pairs", "pairs")}))


def write_modes(m, path):
    """Plain text for the Rust player: 'd_z d_h' then 're im rz_re rz_im rh_re rh_im' per pair."""
    lines = [f"{m['d_z']!r} {m['d_h']!r}"]
    for (a, b), (c, d), (e, g) in zip(m["poles"], m["res_z"], m["res_h"]):
        lines.append(" ".join(repr(float(v)) for v in (a, b, c, d, e, g)))
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
