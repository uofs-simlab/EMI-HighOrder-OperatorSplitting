from irksome import *
import numpy
import math

# Implicit Methods for irksome.

class AscherPetzold(ButcherTableaux.ButcherTableau):
	""" Second-order, 2-stage, scheme from Singly Diagonally 
	Implicit Runge-Kutta Methods for Stiff O.D.E.'s,
	L. R. Petzold - Computer Methods for ODEs and DAEs. 1998. pp106. 
	or Diagonally Implicit Runge-Kutta Methods for Stiff O.D.E.'s,
	R. Alexander, SINUM 14(6): 1006-1021, 1977.
	"""
	def __init__(self, x):
		self.x = x
		A = numpy.array([[x, 0.0], [1.0-x, x]])
		b = numpy.array([1.0-x, x])
		c = numpy.array([x, 1.0])
		super(AscherPetzold, self).__init__(A, b, None, c, 2)

	def __str__(self):
		return "AscherPetzold(%f)" % self.x


class PareschiRusso3(ButcherTableaux.ButcherTableau):
	""" Third order, diagonally implicit, 4-stage.
	L-stable  from  Pareschi, L., & Russo, G. (2005). Implicit-explicit 
	Runge-Kutta schemes and applications to hyperbolic systems with relaxation. 
	Journal of Scientific computing, 25, 129-155.."""
	def __init__(self):
		alpha = 0.24169426078821
		beta = 0.06042356519705
		eta = 0.12915286960590
		A = numpy.array([
			[alpha, 0.0, 0.0, 0.0],
			[-alpha, alpha, 0.0, 0.0],
			[0.0, 1-alpha, alpha, 0.0],
			[beta, eta, 1/2 - beta-eta-alpha, alpha],
			])
		b = numpy.array([0, 1/6, 1/6, 2/3])
		c = numpy.array([alpha, 0, 1, 1/2])
		super(PareschiRusso3, self).__init__(A, b, None, c, 3)

	def __str__(self):
		return "PareschiRusso3()"


class HairerNorsettWanner(ButcherTableaux.ButcherTableau):
	""" Third order, diagonally implicit, 2-stage.
	L-stable  from  E. Hairer, S.R Ncrsett and G. Wanner, Solving 
	Ordinary Differential Equations I: Nonstiff Problems
	(Springer, New York, 1993).."""
	def __init__(self):
		x = (3+(3**(1/2)))/6
		A = numpy.array([[x, 0.0],[1-2*x, x]])
		b = numpy.array([1/2, 1/2])
		c = numpy.array([x, 1-x])
		super(HairerNorsettWanner, self).__init__(A, b, None, c, 3)

	def __str__(self):
		return "HairerNorsettWanner()"


class HairerWanner(ButcherTableaux.ButcherTableau):
	""" Fourth-order, 5-stage, scheme from Singly Diagonally 
	Implicit Runge-Kutta Methods for Stiff O.D.E.'s,
	Ernst Hairer, Gerhard Wanner (auth.) - Solving Ordinary 
	Differential Equations II_ Stiff and Differential-Algebraic Problems 
	(1991, Springer). pp107. """
	def __init__(self):
		A = numpy.array([
			[1.0/4.0, 0.0, 0.0, 0.0, 0.0], 
			[1.0/2.0, 1.0/4.0, 0.0, 0.0, 0.0],
			[17.0/50.0, -1.0/25.0, 1.0/4.0, 0.0, 0.0],
			[371.0/1360.0, -137.0/2720.0, 15.0/544.0, 1.0/4.0, 0.0],
			[25.0/24.0, -49.0/48.0, 125.0/16.0, -85.0/12.0, 1.0/4.0]
			])
		b = numpy.array([25.0/24.0, -49.0/48.0, 125.0/16.0, -85.0/12.0, 1.0/4.0])
		c = numpy.array([1.0/4.0, 3.0/4.0, 11.0/20.0, 1.0/2.0, 1.0])
		super(HairerWanner, self).__init__(A, b, None, c, 4)

	def __str__(self):
		return "HairerWanner()"

class Crouzeix(ButcherTableaux.ButcherTableau):
	""" Fourth-order, 3-stage, A-stable,
	Crouzeix, M. (1975). Sur l'approximation des équations différentielles 
	opérationnelles linéaires par des méthodes de Runge-Kutta (Doctoral 
	dissertation, Université de Paris VI).. """
	def __init__(self):
		alpha=2*math.cos(math.pi/18)/(3**(1/2))
		A = numpy.array([
			[(1+alpha)/2, 0.0, 0.0], 
			[-alpha/2, (1+alpha)/2, 0.0],
			[1+alpha, -(1+2*alpha), (1+alpha)/2]
			])
		b = numpy.array([1/(6*(alpha**2)), 1-1/(3*(alpha**2)), 1/(6*(alpha**2))])
		c = numpy.array([(1+alpha)/2, 1/2, (1-alpha)/2])
		super(Crouzeix, self).__init__(A, b, None, c, 4)

	def __str__(self):
		return "Crouzeix()"