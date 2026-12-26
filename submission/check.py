"""Exact algebra and conservative rational bounds for the PC-13660 estimates."""
from fractions import Fraction as Q
import sympy as s

# Probability measure, so individual Fourier multipliers obey the l4/3 bound.
# Max-norm shells contain 8n points and sum n^(-3) <= 1+int_1^inf x^(-3) dx.
assert 4*12<3**4
d=Q(1,16)
den=Q(1,2)-d
assert (2+d)/den<5 and 1/den<3
# (9) uses sqrt(2)<3/2, gradient coefficients for delta, D and delta*|cy|.
assert (1+Q(3,2))*(2+d)+5*(1+d)<12
assert 1+Q(3,2)+3*(1+d)<12
assert 2<12
assert 3*(1+d)+5*d<4
pi=Q(22,7)
margin=Q(3,8)-24*(2*pi+64*pi*pi)/65536
assert margin>Q(1,8)
assert Q(3,8)-24*(2*3+64*3**2)/32768<Q(1,8)
assert 64*pi<256
print("Flux constants passed. Trace gap fraction exceeds",margin)
print("Doubling the combined smallness allowance breaks this gap estimate.")

p=s.Symbol("p",positive=True)
sigma=(2*p-2)/(3*p-2)
assert s.cancel(sigma/(1-sigma)-2+2/p)==0
assert s.cancel(sigma/2+(1-sigma)/p-p/(3*p-2))==0
assert s.limit(sigma,p,s.oo)==s.Rational(2,3)
# Exact fourth moment by constant Fourier coefficient extraction.
x,y,A,B=s.symbols('x y A B',real=True)
W=A*(x+1/x)/2+B*(y+1/y)/2
m4=(W**4).expand().coeff(x,0).coeff(y,0)
assert s.expand(m4-3*(A*A+B*B)**2/8-3*A*A*B*B/4)==0
print("Interpolation powers, p=infinity and fourth-moment identity passed.")

# At the reference state take an arbitrary velocity in the moving frame
# and compute the correction explicitly, without any norm estimate.
b,cx,cy=s.symbols('b cx cy',real=True)
W=s.cos(x)+b*s.cos(y)
v=s.Matrix([-b*s.sin(y)-cx,s.sin(x)-cy])
P=s.Matrix([cx*s.cos(x),b*cy*s.cos(y)])
F=W**2/2+cy*s.sin(x)-b*cx*s.sin(y)
J=W*v+P
def div(J):
    return s.simplify(J[0].diff(x)+J[1].diff(y))
assert div(J)==0 and div(W*v-P)!=0
assert (J-s.Matrix([F.diff(y),-F.diff(x)])).applyfunc(s.expand)==s.zeros(2,1)
assert s.expand(v.dot(s.Matrix([F.diff(x),F.diff(y)]))-
                v.dot(s.Matrix([-P[1],P[0]])))==0
assert s.simplify(div(W*v).subs({cx:0,b:0}))==0
assert s.simplify(div(W*v).subs({cx:1,b:0}))==s.sin(x)
print("Manufactured Hodge pair and orientation passed. Wrong flux sign and transverse shear drift rejected.")
