"""Rigorous upper bound for Brun's constant via the shifted-interval sieve.
B <= B(x0) + 2*int_0^inf (U(y) + 2 sqrt(y)) / (x0+y)^2 dy,
U(y) = 8 C y / (log y (log y + F(y)))  [Riesel-Vaughan / Platt-Trudgian Lemma 2, applied to (x0, x0+y]].
All arithmetic in mpmath interval arithmetic; we take upper endpoints."""
from mpmath import iv, mpf
iv.dps = 40
C  = iv.mpf('1.320324')                     # C > 2*prod p(p-2)/(p-1)^2  (PT: 1.320323 < C < 1.320324)
A6 = iv.mpf('8.72606'); A7 = iv.mpf('-8.13199'); A8 = iv.mpf('14580.01753'); A9 = iv.mpf('27.63359')
al = iv.mpf(2)/5
x0 = iv.mpf('4e18'); B0 = iv.mpf('1.840518')  # PT Lemma 6: B(4e18) < 1.840518
def Flow(u):  # lower bound for F at log y = u (F is increasing in u); F>=0 always
    u = iv.mpf(u)
    v = A6 + A7/u - A8/(iv.exp(al/2*u)*u) - A9/(iv.exp(u/2)*u)
    return max(mpf(0), v.a)
def Kup(u):  # upper bound of 8C/(L(L+F)) on [u, ...] using lower end (decreasing in u)
    u = iv.mpf(u); F = iv.mpf(Flow(u))
    return (8*C/(u*(u+F))).b
def Prim(u):  # antiderivative of y/(x0+y)^2 at y=e^u : log(x0+y) + x0/(x0+y)
    y = iv.exp(iv.mpf(u)); return iv.log(x0+y) + x0/(x0+y)
u0 = 16; uend = 20000
total = iv.mpf(0)
u = mpf(u0); Pu = Prim(u)
while u < uend:
    w = mpf('0.001') * max(1, u/40)
    un = min(u + w, mpf(uend)); Pn = Prim(un)
    total += 2 * iv.mpf(Kup(u)) * (Pn - Pu)     # 2*int U(y)/(x0+y)^2 over the cell
    u, Pu = un, Pn
small = iv.mpf(2)*(iv.exp(16)**2/2 + iv.exp(16))/x0**2   # y<=e^16: count <= y+1
tail  = 16*C/uend                                         # y>=e^20000: F>=0, y/(x0+y)^2<=1/y
sq    = 4*iv.pi/(2*iv.sqrt(x0))                           # 2*int 2sqrt(y)/(x0+y)^2
# rounding: interval (x0,x0+y] has <= ceil(y) <= y+1 integers -> U(y+1)<=U(y)+K, sqrt(y+1)<=sqrt(y)+1
margin = 2*iv.mpf(Kup(16))*2/x0 + 8/x0
bound = B0 + total + small + tail + sq + margin
print('B <', bound.b)
