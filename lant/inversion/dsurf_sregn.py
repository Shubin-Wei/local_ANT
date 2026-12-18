"""Analytical Rayleigh-wave phase and group velocity depth kernels (sregn96 / Rodi 1975) in Numba.

Computes exact partial derivatives dc/dVs, dc/dVp, dc/drho for a spherical layered model from a
single dispersion root search (Herrmann 2013, Computer Programs in Seismology, sregn96; following
the clean structure of nqdu/JDSurfG sregn96.cpp), then maps them to the grid nodes along the
Brocher (2005) relation.
"""

import math

import numpy as np
from numba import njit

from . import dsurf_disp96 as D

F4 = np.float32
F8 = np.float64

_PI_F = F8(F4(3.1415926535898))
_TINY5 = F8(F4(1.0e-5))
_AR = 6370.0  # matches dsurf_disp96._AR
_EXP_RHO = F8(F4(-2.275))

# Brocher (2005) polynomial derivatives:
#   Vp(Vs) = b0 + b1*Vs - b2*Vs^2 + b3*Vs^3 - b4*Vs^4
#   rho(Vp) = r0*Vp - r1*Vp^2 + r2*Vp^3 - r3*Vp^4 + r4*Vp^5
_B0, _B1, _B2, _B3, _B4 = (F8(x) for x in (0.9409, 2.0947, 0.8206, 0.2683, 0.0251))
_R0, _R1, _R2, _R3, _R4 = (F8(x) for x in (1.6612, 0.4721, 0.0671, 0.0043, 0.000106))


@njit(cache=True, nogil=True)
def _cdiv(ar, ai, br, bi):
    """Complex division (ar + i*ai) / (br + i*bi) using Smith's algorithm."""
    if abs(br) < abs(bi):
        r = br / bi
        d = br * r + bi
        return (ar * r + ai) / d, (ai * r - ar) / d
    r = bi / br
    d = bi * r + br
    return (ai * r + ar) / d, (ai - ar * r) / d


@njit(cache=True, nogil=True)
def _cexp(ar, ai):
    e = math.exp(ar)
    if ai == 0.0:
        return e, 0.0
    return e * math.cos(ai), e * math.sin(ai)


@njit(cache=True, nogil=True)
def _csqrt_real(x):
    if x >= 0.0:
        return math.sqrt(x), 0.0
    return 0.0, math.sqrt(-x)


@njit(cache=True, nogil=True)
def _ffunc(nr, ni, dm):
    if math.hypot(nr, ni) < 1.0e-8:
        return dm, 0.0
    argr, argi = nr * dm, ni * dm
    exr, exi = 0.0, 0.0
    if argr < 40.0:
        exr, exi = _cexp(-2.0 * argr, -2.0 * argi)
    return _cdiv(1.0 - exr, -exi, 2.0 * nr, 2.0 * ni)


@njit(cache=True, nogil=True)
def _gfunc(nr, ni, dm):
    argr = nr * dm
    if argr < 75.0:
        er, ei = _cexp(-argr, -ni * dm)
        return er * dm, ei * dm
    return 0.0, 0.0


@njit(cache=True, nogil=True)
def _h1func(ar, ai, br, bi, dm):
    sr, si = br + ar, bi + ai
    if math.hypot(sr, si) < 1.0e-8:
        return dm, 0.0
    argr = sr * dm
    exr, exi = 0.0, 0.0
    if argr < 40.0:
        exr, exi = _cexp(-argr, -si * dm)
    return _cdiv(1.0 - exr, -exi, sr, si)


@njit(cache=True, nogil=True)
def _h2func(ar, ai, br, bi, dm):
    dr, di = br - ar, bi - ai
    if math.hypot(dr, di) < 1.0e-8:
        return dm, 0.0
    exqp_r, exqp_i = 0.0, 0.0
    if ar * dm < 40.0:
        exqp_r, exqp_i = _cexp(-ar * dm, -ai * dm)
    exqq_r, exqq_i = 0.0, 0.0
    if br * dm < 40.0:
        exqq_r, exqq_i = _cexp(-br * dm, -bi * dm)
    return _cdiv(exqq_r - exqp_r, exqq_i - exqp_i, -dr, -di)


@njit(cache=True, nogil=True)
def _varsv1(x, zd):
    if x >= 0.0:
        r = math.sqrt(x)
        pr = r * zd
        pex = pr
        pfac = math.exp(-2.0 * pr) if pr < 30.0 else 0.0
        cosp = 0.5 + 0.5 * pfac
        sre = 0.5 - 0.5 * pfac
        rsinp = r * sre
        sinpr = zd if (abs(pr) < _TINY5 and r < _TINY5) else sre / r
        return cosp, rsinp, sinpr, pex
    s = math.sqrt(-x)
    pi = s * zd
    cosp = math.cos(pi)
    sn = math.sin(pi)
    rsinp = -(s * sn)
    sinpr = zd if s < _TINY5 else sn / s
    return cosp, rsinp, sinpr, 0.0


@njit(cache=True, nogil=True)
def _normc5(ee):
    t1 = 0.0
    for i in range(5):
        a = abs(ee[i])
        if a > t1:
            t1 = a
    if t1 < 1.0e-40:
        t1 = 1.0
    for i in range(5):
        ee[i] /= t1
    return math.log(t1)


@njit(cache=True, nogil=True)
def _normc4(aa):
    t1 = 0.0
    for i in range(4):
        a = abs(aa[i])
        if a > t1:
            t1 = a
    if t1 < 1.0e-40:
        t1 = 1.0
    for i in range(4):
        aa[i] /= t1
    return math.log(t1)


@njit(cache=True, nogil=True)
def _sregn96_flat(n, zd, za, zb, zrho, vtp, rtp, rhof, rho2f, bb2f, t, c, dcda, dcdb, dcdr):
    """Analytical phase-velocity partials (dc/da, dc/db, dc/drho) with respect to the spherical
    sublayer parameters (flat-earth c, matching dsurf_disp96.surfdisp96)."""
    omega = 2.0 * _PI_F / t
    wvno = omega / c
    wvno2 = wvno * wvno
    om2 = omega * omega

    xa = np.empty(n, F8)
    xb = np.empty(n, F8)
    cosp = np.empty(n, F8)
    rsinp = np.empty(n, F8)
    sinpr = np.empty(n, F8)
    cossv = np.empty(n, F8)
    rsinsv = np.empty(n, F8)
    sinsvr = np.empty(n, F8)
    pex = np.empty(n, F8)
    svex = np.empty(n, F8)

    for m in range(n):
        xka = omega / za[m]
        xkb = omega / zb[m]
        xa[m] = wvno2 - xka * xka
        xb[m] = wvno2 - xkb * xkb
        if m < n - 1:
            cosp[m], rsinp[m], sinpr[m], pex[m] = _varsv1(xa[m], zd[m])
            cossv[m], rsinsv[m], sinsvr[m], svex[m] = _varsv1(xb[m], zd[m])

    # Upward Dunkin compound sweep from halfspace
    cd = np.empty((5, n), F8)
    exe = np.empty(n, F8)
    mm = n - 1
    rar, rai = _csqrt_real(xa[mm])
    rbr, rbi = _csqrt_real(xb[mm])
    zr = zrho[mm]
    gam = zb[mm] * wvno / omega
    gam = 2.0 * gam * gam
    gamm1 = gam - 1.0

    # Complex products for halfspace g[0..4]
    # rar*rbr - rai*rbi, rar*rbi + rai*rbr
    rab_r = rar * rbr - rai * rbi
    rab_i = rar * rbi + rai * rbr
    z2om4 = zr * zr * om2 * om2
    g1r = z2om4 * (-gam * gam * rab_r + wvno2 * gamm1 * gamm1)
    g1i = z2om4 * (-gam * gam * rab_i)
    g2r = -zr * wvno2 * rar * om2
    g2i = -zr * wvno2 * rai * om2
    t3r = wvno2 * gamm1 - gam * rab_r
    t3i = -gam * rab_i
    g3r = -zr * t3r * om2 * wvno
    g3i = -zr * t3i * om2 * wvno
    g4r = zr * wvno2 * rbr * om2
    g4i = zr * wvno2 * rbi * om2
    g5r = wvno2 * (wvno2 - rab_r)
    g5i = wvno2 * (-rab_i)
    den_r = -z2om4 * wvno2 * rab_r
    den_i = -z2om4 * wvno2 * rab_i

    cd[0, mm], _ = _cdiv(0.25 * g1r, 0.25 * g1i, den_r, den_i)
    cd[1, mm], _ = _cdiv(0.25 * g2r, 0.25 * g2i, den_r, den_i)
    cd[2, mm], _ = _cdiv(0.25 * g3r, 0.25 * g3i, den_r, den_i)
    cd[3, mm], _ = _cdiv(0.25 * g4r, 0.25 * g4i, den_r, den_i)
    cd[4, mm], _ = _cdiv(0.25 * g5r, 0.25 * g5i, den_r, den_i)
    exe[mm] = 0.0

    ee = np.empty(5, F8)
    exsum = 0.0
    for m in range(mm - 1, -1, -1):
        cp, rp, spr = cosp[m], rsinp[m], sinpr[m]
        cq, rq, sqr = cossv[m], rsinsv[m], sinsvr[m]
        rho = rhof[m]
        rho2 = rho2f[m]
        c0, c1, c2, c3, c4 = cd[0, m + 1], cd[1, m + 1], cd[2, m + 1], cd[3, m + 1], cd[4, m + 1]
        exa_ = pex[m] + svex[m]
        a0 = math.exp(-exa_) if exa_ < 60.0 else 0.0
        cpcq = cp * cq
        cpy = cp * sqr
        cpz = cp * rq
        cqw = cq * spr
        cqx = cq * rp
        xy = rp * sqr
        xz = rp * rq
        wy = spr * sqr
        wz = spr * rq
        gam = bb2f[m] * wvno2 / om2
        gam2 = gam * gam
        gamm1 = gam - 1.0
        gamm2 = gamm1 * gamm1
        cqww2 = cqw * wvno2
        cqxw2 = cqx / wvno2
        gg1 = gam * gamm1
        a0c = 2.0 * (a0 - cpcq)
        xz2 = xz / wvno2
        gxz2 = gam * xz2
        g2xz2 = gam2 * xz2
        a0cgg1 = a0c * (gam + gamm1)
        wy2 = wy * wvno2
        g2wy2 = gamm2 * wy2
        g1wy2 = gamm1 * wy2
        rom2 = rho * om2

        temp = a0c * gg1 + g2xz2 + g2wy2
        ca33 = a0 + temp + temp
        ca11 = cpcq - temp
        ca12 = (-cqx + wvno2 * cpy) / rom2
        temp = 0.5 * a0cgg1 + gxz2 + g1wy2
        ca13 = wvno * temp / rom2
        ca14 = (-cqww2 + cpz) / rom2
        temp = wvno2 * (a0c + wy2) + xz
        ca15 = -temp / (rho2 * om2 * om2)
        ca21 = (-gamm2 * cqw + gam2 * cpz / wvno2) * rho * om2
        ca22 = cpcq
        ca23 = (gamm1 * cqww2 - gam * cpz) / wvno
        ca24 = -wz
        ca25 = ca14
        temp = 0.5 * a0cgg1 * gg1 + gam2 * gxz2 + gamm2 * g1wy2
        ca31 = -2.0 * temp * rho * om2 / wvno
        ca32 = -wvno * (gam * cqxw2 - gamm1 * cpy) * 2.0
        ca34 = -2.0 * ca23
        ca35 = -2.0 * ca13
        ca41 = (-gam2 * cqxw2 + gamm2 * cpy) * rho * om2
        ca42 = -xy
        ca43 = -ca32 / 2.0
        ca44 = ca22
        ca45 = ca12
        temp = gamm2 * (a0c * gam2 + g2wy2) + gam2 * g2xz2
        ca51 = -rho2 * om2 * om2 * temp / wvno2
        ca52 = ca41
        ca53 = -ca31 / 2.0
        ca54 = ca21
        ca55 = ca11

        ee[0] = c0 * ca11 + c1 * ca21 + c2 * ca31 + c3 * ca41 + c4 * ca51
        ee[1] = c0 * ca12 + c1 * ca22 + c2 * ca32 + c3 * ca42 + c4 * ca52
        ee[2] = c0 * ca13 + c1 * ca23 + c2 * ca33 + c3 * ca43 + c4 * ca53
        ee[3] = c0 * ca14 + c1 * ca24 + c2 * ca34 + c3 * ca44 + c4 * ca54
        ee[4] = c0 * ca15 + c1 * ca25 + c2 * ca35 + c3 * ca45 + c4 * ca55

        exn = _normc5(ee)
        exsum = exsum + pex[m] + svex[m] + exn
        exe[m] = exsum
        for k in range(5):
            cd[k, m] = ee[k]

    # Downward Haskell propagator sweep from surface
    vv = np.empty((4, n), F8)
    exa = np.empty(n, F8)
    vv[0, 0], vv[1, 0], vv[2, 0], vv[3, 0] = 1.0, 0.0, 0.0, 0.0
    exa[0] = 0.0
    aa0 = np.empty(4, F8)
    exsum = 0.0
    for m in range(mm):
        cp, rp, spr = cosp[m], rsinp[m], sinpr[m]
        rho = rhof[m]
        v0, v1, v2, v3 = vv[0, m], vv[1, m], vv[2, m], vv[3, m]
        dfac = 0.0 if (pex[m] - svex[m]) > 70.0 else math.exp(svex[m] - pex[m])
        cq = dfac * cossv[m]
        rq = dfac * rsinsv[m]
        sqr = dfac * sinsvr[m]
        gam = bb2f[m] * wvno2 / om2
        gamm1 = gam - 1.0
        rom2 = rho * om2
        cpq = cp - cq
        a11 = cq + gam * cpq
        a12 = -wvno * gamm1 * spr + gam * rq / wvno
        a13 = -wvno * cpq / rom2
        a14 = (wvno2 * spr - rq) / rom2
        a21 = gam * rp / wvno - wvno * gamm1 * sqr
        a22 = cp - gam * cpq
        a23 = (-rp + wvno2 * sqr) / rom2
        a24 = -a13
        a31 = rom2 * gam * gamm1 * cpq / wvno
        a32 = rom2 * (-gamm1 * gamm1 * spr + gam * gam * rq / wvno2)
        a33 = a22
        a34 = -a12
        a41 = rom2 * (gam * gam * rp / wvno2 - gamm1 * gamm1 * sqr)
        a42 = -a31
        a43 = -a21
        a44 = a11

        aa0[0] = a11 * v0 + a12 * v1 + a13 * v2 + a14 * v3
        aa0[1] = a21 * v0 + a22 * v1 + a23 * v2 + a24 * v3
        aa0[2] = a31 * v0 + a32 * v1 + a33 * v2 + a34 * v3
        aa0[3] = a41 * v0 + a42 * v1 + a43 * v2 + a44 * v3

        ex2 = _normc4(aa0)
        exsum = exsum + pex[m] + ex2
        exa[m + 1] = exsum
        for k in range(4):
            vv[k, m + 1] = aa0[k]

    # Eigenfunctions Ur, Uz, Tz, Tr
    ur = np.empty(n, F8)
    uz = np.empty(n, F8)
    tz = np.empty(n, F8)
    tr = np.empty(n, F8)
    f1213 = -cd[1, 0]
    ur[0] = cd[2, 0] / cd[1, 0]
    uz[0] = 1.0
    tz[0] = 0.0
    tr[0] = 0.0
    exe1 = exe[0]
    for i in range(1, n):
        cd1, cd2, cd3 = cd[0, i], cd[1, i], cd[2, i]
        cd4, cd5, cd6 = -cd[2, i], cd[3, i], cd[4, i]
        tz1, tz2, tz3, tz4 = -vv[3, i], -vv[2, i], vv[1, i], vv[0, i]
        ext = exa[i] + exe[i] - exe1
        if -80.0 < ext < 80.0:
            fact = math.exp(ext) / f1213
            ur[i] = (tz2 * cd6 - tz3 * cd5 + tz4 * cd4) * fact
            uz[i] = (-tz1 * cd6 + tz3 * cd3 - tz4 * cd2) * fact
            tz[i] = (tz1 * cd5 - tz2 * cd3 + tz4 * cd1) * fact
            tr[i] = (-tz1 * cd4 + tz2 * cd2 - tz3 * cd1) * fact
        else:
            ur[i] = uz[i] = tz[i] = tr[i] = 0.0

    # Energy integrals & phase-velocity partials
    sumi0 = 0.0
    sumi1 = 0.0
    sumi2 = 0.0
    Er = np.empty((4, 4), F8)
    Ei = np.empty((4, 4), F8)
    Mr = np.empty((4, 4), F8)
    Mi = np.empty((4, 4), F8)
    wr = np.empty((4, 4), F8)
    wi = np.empty((4, 4), F8)

    for m in range(n):
        zr = zrho[m]
        dm = zd[m]
        rar, rai = _csqrt_real(xa[m])
        rbr, rbi = _csqrt_real(xb[m])
        rom2 = zr * om2
        gam = zb[m] * wvno / omega
        gam = 2.0 * gam * gam
        gamm1 = gam - 1.0
        rg1 = rom2 * gamm1
        rgam = rom2 * gam

        # 4x4 E matrix
        e32r, e32i = rgam * rbr / wvno, rgam * rbi / wvno
        e41r, e41i = rgam * rar / wvno, rgam * rai / wvno
        Er[0, 0], Ei[0, 0] = wvno, 0.0
        Er[0, 1], Ei[0, 1] = rbr, rbi
        Er[0, 2], Ei[0, 2] = wvno, 0.0
        Er[0, 3], Ei[0, 3] = -rbr, -rbi
        Er[1, 0], Ei[1, 0] = rar, rai
        Er[1, 1], Ei[1, 1] = wvno, 0.0
        Er[1, 2], Ei[1, 2] = -rar, -rai
        Er[1, 3], Ei[1, 3] = wvno, 0.0
        Er[2, 0], Ei[2, 0] = rg1, 0.0
        Er[2, 1], Ei[2, 1] = e32r, e32i
        Er[2, 2], Ei[2, 2] = rg1, 0.0
        Er[2, 3], Ei[2, 3] = -e32r, -e32i
        Er[3, 0], Ei[3, 0] = e41r, e41i
        Er[3, 1], Ei[3, 1] = rg1, 0.0
        Er[3, 2], Ei[3, 2] = -e41r, -e41i
        Er[3, 3], Ei[3, 3] = rg1, 0.0

        hg = 0.5 * gam / wvno
        hr = -0.5 / rom2
        i12r, i12i = _cdiv(-0.5 * gamm1, 0.0, rar, rai)
        i14r, i14i = _cdiv(0.5 * wvno, 0.0, rom2 * rar, rom2 * rai)
        i21r, i21i = _cdiv(-0.5 * gamm1, 0.0, rbr, rbi)
        i23r, i23i = _cdiv(0.5 * wvno, 0.0, rom2 * rbr, rom2 * rbi)

        u0, u1, u2, u3 = ur[m], uz[m], tz[m], tr[m]
        km1pdr = hg * u0 - i12r * u1 + hr * u2 - i14r * u3
        km1pdi = -i12i * u1 - i14i * u3
        km1sdr = -i21r * u0 + hg * u1 - i23r * u2 + hr * u3
        km1sdi = -i21i * u0 - i23i * u2

        for k in range(4):
            for l in range(4):
                Mr[k, l] = 0.0
                Mi[k, l] = 0.0

        if m < n - 1:
            w0, w1, w2, w3 = ur[m + 1], uz[m + 1], tz[m + 1], tr[m + 1]
            kmpur = hg * w0 + i12r * w1 + hr * w2 + i14r * w3
            kmpui = i12i * w1 + i14i * w3
            kmsur = i21r * w0 + hg * w1 + i23r * w2 + hr * w3
            kmsui = i21i * w0 + i23i * w2

            far, fai = _ffunc(rar, rai, dm)
            gar, gai = _gfunc(rar, rai, dm)
            fbr, fbi = _ffunc(rbr, rbi, dm)
            gbr, gbi = _gfunc(rbr, rbi, dm)
            h1r, h1i = _h1func(rar, rai, rbr, rbi, dm)
            h2r, h2i = _h2func(rar, rai, rbr, rbi, dm)

            # kmpu^2 * FA
            p2r, p2i = kmpur * kmpur - kmpui * kmpui, 2.0 * kmpur * kmpui
            Mr[0, 0], Mi[0, 0] = p2r * far - p2i * fai, p2r * fai + p2i * far
            # km1pd^2 * FA
            p2r, p2i = km1pdr * km1pdr - km1pdi * km1pdi, 2.0 * km1pdr * km1pdi
            Mr[2, 2], Mi[2, 2] = p2r * far - p2i * fai, p2r * fai + p2i * far
            # kmsu^2 * FB
            p2r, p2i = kmsur * kmsur - kmsui * kmsui, 2.0 * kmsur * kmsui
            Mr[1, 1], Mi[1, 1] = p2r * fbr - p2i * fbi, p2r * fbi + p2i * fbr
            # km1sd^2 * FB
            p2r, p2i = km1sdr * km1sdr - km1sdi * km1sdi, 2.0 * km1sdr * km1sdi
            Mr[3, 3], Mi[3, 3] = p2r * fbr - p2i * fbi, p2r * fbi + p2i * fbr
            # H1 * kmpu * kmsu
            pr, pi = kmpur * kmsur - kmpui * kmsui, kmpur * kmsui + kmpui * kmsur
            Mr[0, 1] = Mr[1, 0] = h1r * pr - h1i * pi
            Mi[0, 1] = Mi[1, 0] = h1r * pi + h1i * pr
            # H1 * km1pd * km1sd
            pr, pi = km1pdr * km1sdr - km1pdi * km1sdi, km1pdr * km1sdi + km1pdi * km1sdr
            Mr[2, 3] = Mr[3, 2] = h1r * pr - h1i * pi
            Mi[2, 3] = Mi[3, 2] = h1r * pi + h1i * pr
            # H2 * kmpu * km1sd
            pr, pi = kmpur * km1sdr - kmpui * km1sdi, kmpur * km1sdi + kmpui * km1sdr
            Mr[0, 3] = Mr[3, 0] = h2r * pr - h2i * pi
            Mi[0, 3] = Mi[3, 0] = h2r * pi + h2i * pr
            # H2 * km1pd * kmsu
            pr, pi = km1pdr * kmsur - km1pdi * kmsui, km1pdr * kmsui + km1pdi * kmsur
            Mr[1, 2] = Mr[2, 1] = h2r * pr - h2i * pi
            Mi[1, 2] = Mi[2, 1] = h2r * pi + h2i * pr
            # GA * kmpu * km1pd
            pr, pi = kmpur * km1pdr - kmpui * km1pdi, kmpur * km1pdi + kmpui * km1pdr
            Mr[0, 2] = Mr[2, 0] = gar * pr - gai * pi
            Mi[0, 2] = Mi[2, 0] = gar * pi + gai * pr
            # GB * kmsu * km1sd
            pr, pi = kmsur * km1sdr - kmsui * km1sdi, kmsur * km1sdi + kmsui * km1sdr
            Mr[1, 3] = Mr[3, 1] = gbr * pr - gbi * pi
            Mi[1, 3] = Mi[3, 1] = gbr * pi + gbi * pr
        else:
            p2r, p2i = km1pdr * km1pdr - km1pdi * km1pdi, 2.0 * km1pdr * km1pdi
            Mr[2, 2], Mi[2, 2] = _cdiv(p2r, p2i, 2.0 * rar, 2.0 * rai)
            pr, pi = km1pdr * km1sdr - km1pdi * km1sdi, km1pdr * km1sdi + km1pdi * km1sdr
            Mr[2, 3], Mi[2, 3] = _cdiv(pr, pi, rar + rbr, rai + rbi)
            Mr[3, 2], Mi[3, 2] = Mr[2, 3], Mi[2, 3]
            p2r, p2i = km1sdr * km1sdr - km1sdi * km1sdi, 2.0 * km1sdr * km1sdi
            Mr[3, 3], Mi[3, 3] = _cdiv(p2r, p2i, 2.0 * rbr, 2.0 * rbi)

        for j in range(4):
            for k in range(4):
                sr, si = 0.0, 0.0
                for l in range(4):
                    sr += Mr[k, l] * Er[j, l] - Mi[k, l] * Ei[j, l]
                    si += Mr[k, l] * Ei[j, l] + Mi[k, l] * Er[j, l]
                wr[j, k], wi[j, k] = sr, si

        int11 = int13 = int22 = int24 = int33 = int44 = 0.0
        for k in range(4):
            int11 += Er[0, k] * wr[0, k] - Ei[0, k] * wi[0, k]
            int13 += Er[0, k] * wr[2, k] - Ei[0, k] * wi[2, k]
            int22 += Er[1, k] * wr[1, k] - Ei[1, k] * wi[1, k]
            int24 += Er[1, k] * wr[3, k] - Ei[1, k] * wi[3, k]
            int33 += Er[2, k] * wr[2, k] - Ei[2, k] * wi[2, k]
            int44 += Er[3, k] * wr[3, k] - Ei[3, k] * wi[3, k]

        ah = za[m]
        bv = zb[m]
        tl = zr * bv * bv
        ta = zr * ah * ah
        tf = ta - 2.0 * tl
        a12 = -wvno
        a14 = 1.0 / tl
        a21 = wvno * tf / ta
        a23 = 1.0 / ta

        urur = int11
        uzuz = int22
        durdur = a12 * a12 * int22 + 2.0 * a12 * a14 * int24 + a14 * a14 * int44
        duzduz = a21 * a21 * int11 + 2.0 * a21 * a23 * int13 + a23 * a23 * int33
        urduz = a21 * int11 + a23 * int13
        uzdur = a12 * int22 + a14 * int24

        sumi0 += zr * (urur + uzuz)
        sumi1 += tl * uzuz + ta * urur
        sumi2 += tl * uzdur - tf * urduz

        facah = zr * ah * (urur - 2.0 * urduz / wvno)
        facav = zr * ah * duzduz / wvno2
        facbv = zr * bv * (uzuz + 2.0 * uzdur / wvno + durdur / wvno2 + 4.0 * urduz / wvno)
        dcda[m] = facah + facav
        dcdb[m] = facbv
        dcdr[m] = 0.5 * (ah * (facah + facav) + bv * facbv) / zr - 0.5 * c * c * (urur + uzuz)

    ugr = (wvno * sumi1 + sumi2) / (omega * sumi0)
    us0 = ugr * sumi0
    for m in range(n):
        dcda[m] = (dcda[m] / us0) * vtp[m]
        dcdb[m] = (dcdb[m] / us0) * vtp[m]
        dcdr[m] = (dcdr[m] / us0) * rtp[m]


@njit(cache=True, nogil=True)
def _prepare_flat_model(rmax, rthk, rvp, rvs, rrho):
    """Spherical-to-flat earth transform matching dsurf_disp96.surfdisp96 exactly."""
    zd = np.empty(rmax, F8)
    za = np.empty(rmax, F8)
    zb = np.empty(rmax, F8)
    zrho = np.empty(rmax, F8)
    vtp = np.empty(rmax, F8)
    rtp = np.empty(rmax, F8)
    rhof = np.empty(rmax, F8)
    rho2f = np.empty(rmax, F8)
    bb2f = np.empty(rmax, F8)

    dr = 0.0
    r0 = _AR
    for i in range(rmax):
        dz = 1.0 if i == rmax - 1 else F8(rthk[i])
        dr += dz
        r1 = _AR - dr
        z0 = _AR * math.log(_AR / r0)
        z1 = _AR * math.log(_AR / r1)
        tmp = (_AR + _AR) / (r0 + r1)
        vtp[i] = F8(F4(tmp))
        rtp[i] = F8(F4(tmp) ** _EXP_RHO)
        # Match dsurf_disp96: a[i] = F4(F8(a[i]) * tmp), rho[i] = rtp[i] * btp[i]**_RHOEXP
        af = F4(F8(rvp[i]) * tmp)
        bf = F4(F8(rvs[i]) * tmp)
        rf = F4(rrho[i] * F4(tmp) ** _EXP_RHO)
        za[i] = F8(af)
        zb[i] = F8(bf)
        zrho[i] = F8(rf)
        zd[i] = F8(F4(z1 - z0))
        rhof[i] = F8(rf)
        rho2f[i] = F8(rf * rf)
        bb2f[i] = F8(F4(2.0) * bf * bf)
        r0 = r1
    zd[rmax - 1] = 0.0
    return zd, za, zb, zrho, vtp, rtp, rhof, rho2f, bb2f


@njit(cache=True, nogil=True)
def _param_convert(dep, minthk0, rmax, rdcdm, dcdm, nodes):
    """Exact chain rule from refined midpoint sublayers to grid nodes (matching dsurf_disp96.refine)."""
    for i in range(nodes):
        dcdm[i] = 0.0
    k = 0
    for i in range(dep.size - 1):
        thk = dep[i + 1] - dep[i]
        minthk = thk / minthk0
        ns = int((thk + F4(1.0e-4)) / minthk) + 1
        two_ns = F8(2 * ns)
        for j in range(1, ns + 1):
            w_hi = F8(2 * j - 1) / two_ns
            w_lo = 1.0 - w_hi
            val = rdcdm[k]
            if i < nodes:
                dcdm[i] += val * w_lo
            if i + 1 < nodes:
                dcdm[i + 1] += val * w_hi
            k += 1
    if dep.size - 1 < nodes:
        dcdm[dep.size - 1] += rdcdm[rmax - 1]


@njit(cache=True, nogil=True)
def column_kernel_analytical(dep, vsz, minthk, t, nodes, sen_vs, igr=0, vp_vs=0.0):
    """Phase (igr=0) or group (igr=1) velocities and analytical Brocher-chain derivatives sen_vs[period, node].

    Returns velocities (cg) and True on success, False if any dispersion root failed or derivative is non-finite.
    """
    cg, c_phase, cb_phase = D.column_roots(dep, vsz, minthk, t, igr, vp_vs)  # solve dispersion once
    if not np.all(cg > 0):
        return cg, False
    return cg, kernels_from_roots(dep, vsz, minthk, t, nodes, sen_vs, igr, cg, c_phase, cb_phase, vp_vs)


CHANNEL_DECAY = 7.5  # largest exp-decay of the eigenfunctions above a low-velocity channel for analytical partials


@njit(cache=True, nogil=True)
def _channel_decay(zd, zb, n, t, c):
    """ln of the amplitude decay, sum k sqrt(1 - c^2 / b^2) h over the layers faster than c (in S) above the
    deepest layer slower than c: 0 unless the wave at period t and phase velocity c is guided in a low-velocity
    channel.  Propagated from the surface through these evanescent layers, the eigenfunctions of sregn96 lose their
    precision: on strong channels the partials came out wrong (with the wrong sign, up to 20 times too large for U)
    while still finite where this exceeded 10, and agreed with finite differences where it was below 9."""
    k = 2.0 * _PI_F / (t * c)
    decay, above = 0.0, 0.0
    for i in range(n):
        if zb[i] > c:
            above += k * math.sqrt(1.0 - (c / zb[i]) ** 2) * zd[i]
        else:
            decay = above
    return decay


@njit(cache=True, nogil=True)
def kernels_from_roots(dep, vsz, minthk, t, nodes, sen_vs, igr, cg, c_phase, cb_phase, vp_vs=0.0):
    """The analytical partials sen_vs[period, node] of column_kernel_analytical from the roots (cg, c_phase,
    cb_phase) of dsurf_disp96.column_roots -> False if a derivative is not finite or a period is guided in a
    low-velocity channel (_channel_decay above CHANNEL_DECAY)."""
    vpb, _ = D.brocher(vsz)  # the density follows Brocher's Vp of the node also with vp_vs
    vpz, rhoz = D.materials(vsz, vp_vs)
    rmax, rthk, rvp, rvs, rrho = D.refine(minthk, dep, vpz, vsz, rhoz)
    kmax = t.size
    zd, za, zb, zrho, vtp, rtp, rhof, rho2f, bb2f = _prepare_flat_model(rmax, rthk, rvp, rvs, rrho)

    # Precompute Brocher chain derivatives at the nodes
    dvp_dvs = np.empty(nodes, F8)
    drho_dvs = np.empty(nodes, F8)
    for i in range(nodes):
        v = F8(vsz[i])
        p = F8(vpb[i])
        dp = _B1 - 2.0 * _B2 * v + 3.0 * _B3 * v * v - 4.0 * _B4 * v * v * v
        dr = _R0 - 2.0 * _R1 * p + 3.0 * _R2 * p * p - 4.0 * _R3 * p * p * p + 5.0 * _R4 * p * p * p * p
        dvp_dvs[i] = F8(F4(vp_vs)) if vp_vs > 0 else dp
        drho_dvs[i] = dr * dp

    dcda = np.empty(rmax, F8)
    dcdb = np.empty(rmax, F8)
    dcdr = np.empty(rmax, F8)
    dcda1 = np.empty(rmax, F8)
    dcdb1 = np.empty(rmax, F8)
    dcdr1 = np.empty(rmax, F8)

    ga = np.empty(nodes, F8)
    gb = np.empty(nodes, F8)
    gr = np.empty(nodes, F8)
    ga1 = np.empty(nodes, F8)
    gb1 = np.empty(nodes, F8)
    gr1 = np.empty(nodes, F8)

    for k in range(kmax):
        decay = _channel_decay(zd, zb, rmax, t[k], c_phase[k])
        if igr != 0:  # U from the phase velocities at two periods
            decay = max(decay, _channel_decay(zd, zb, rmax, t[k], cb_phase[k]))
        if decay > CHANNEL_DECAY:
            return False  # the finite differences of dsurf_disp96.column_kernel instead
        if igr == 0:
            _sregn96_flat(rmax, zd, za, zb, zrho, vtp, rtp, rhof, rho2f, bb2f, t[k], c_phase[k], dcda, dcdb, dcdr)
            _param_convert(dep, minthk, rmax, dcda, ga, nodes)
            _param_convert(dep, minthk, rmax, dcdb, gb, nodes)
            _param_convert(dep, minthk, rmax, dcdr, gr, nodes)
            for i in range(nodes):
                val = gb[i] + ga[i] * dvp_dvs[i] + gr[i] * drho_dvs[i]
                if not math.isfinite(val):
                    return False
                sen_vs[k, i] = val
        else:
            t1a = F8(F4(t[k] / F8(D._ONE + D._H)))
            t1b = F8(F4(t[k] / F8(D._ONE - D._H)))
            c0 = c_phase[k]
            c1 = cb_phase[k]
            _sregn96_flat(rmax, zd, za, zb, zrho, vtp, rtp, rhof, rho2f, bb2f, t1a, c0, dcda, dcdb, dcdr)
            _sregn96_flat(rmax, zd, za, zb, zrho, vtp, rtp, rhof, rho2f, bb2f, t1b, c1, dcda1, dcdb1, dcdr1)
            _param_convert(dep, minthk, rmax, dcda, ga, nodes)
            _param_convert(dep, minthk, rmax, dcdb, gb, nodes)
            _param_convert(dep, minthk, rmax, dcdr, gr, nodes)
            _param_convert(dep, minthk, rmax, dcda1, ga1, nodes)
            _param_convert(dep, minthk, rmax, dcdb1, gb1, nodes)
            _param_convert(dep, minthk, rmax, dcdr1, gr1, nodes)
            fa = 1.0 / t1a
            fb = 1.0 / t1b
            u = cg[k]
            coef = (u * u) / (fa - fb)
            w0 = fa / (c0 * c0)
            w1 = fb / (c1 * c1)
            for i in range(nodes):
                dc0 = gb[i] + ga[i] * dvp_dvs[i] + gr[i] * drho_dvs[i]
                dc1 = gb1[i] + ga1[i] * dvp_dvs[i] + gr1[i] * drho_dvs[i]
                val = coef * (w0 * dc0 - w1 * dc1)
                if not math.isfinite(val):
                    return False
                sen_vs[k, i] = val
    return True
