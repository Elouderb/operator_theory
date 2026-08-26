import mpmath as mp
mp.mp.dps=30
A=mp.mpf('25.5250987297')
print(mp.identify(A, ['pi','exp(1)','ln(2)']))
print("A/pi=",mp.nstr(A/mp.pi,10)," A/pi^2=",mp.nstr(A/mp.pi**2,10)," A/pi^3=",mp.nstr(A/mp.pi**3,10))
print("A*pi=",mp.nstr(A*mp.pi,10), " sqrt: ", mp.nstr(mp.sqrt(A),10))
