"""Exact bounds for the delayed imposed preparation."""
from fractions import Fraction as F
import sympy as sy

if not __debug__:
    raise RuntimeError("Enable assertions")

assert F(".99")**3>F(".99")**4
assert (1+F(".01")/3)**3<(F("1.01")*F(".9999"))**4
assert F(3,16)**4<16*F(".99")**5
ra,rb=F('.1597'),F('.1626')
lo,hi=F('.011'),F('.65')
dec=F('.01')
assert ra*(1-dec*hi)>F('.158')
assert dec*lo*F('.158')**2>F('.0000026')
assert dec*hi*F('.158')**2>F('.000162')
assert F('.95')/(1-F('.95')*3*F('.01'))<F('1.05')
assert rb+F('.0008')<F('.164')
assert ra*(1-dec*lo)>F('.1596')
assert F('.162')-F('.1596')==F('.0024')
err=dec*F('.105')*F('.164')*F('.1628')
bound=F('.0000595')+dec*lo*rb**2+F('.0024')**2/2+err
assert bound<F('.000094')
assert dec*F('.105')*F('.1628')<F('.162')
assert F('.93')**4*F('.000504')-F('.00012')>F('.00025')
assert F('.95')**4*F('.000519')-F('.00012')<F('.00032')

# Time derivative of Q + X*B + B^2/2, where B=J-J_final.
X,Y,j,l = sy.symbols("X Y j l")
assert sy.expand(-X*j+(-l*X-j)*Y+X*j+Y*j+l*X*Y)==0
print("Early wait upper bound",float(bound),"late wait lower",float(dec*hi*F('.158')**2))
