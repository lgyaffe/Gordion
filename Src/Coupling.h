#ifndef COUPLING_H
#define COUPLING_H
#include "Poly.h"

class Coupling : public char8		// Adjustable coupling constant
    {
    public:
    doub	value = dfltval ;		 // Coupling value
    int		stage = -1 ;			 // Coupling stage
    const char8& name() const { return *this ; } // Coupling name

    static int indx (const string& s)		// Return coupling index
	{
	if (s.size() < sizeof (char8))
	    for (int i(0) ; i < list.size() ; ++i)
		if (s == list[i].data()) return i ;
	return -1 ;
	}

    static int indx (const char8& name)		// Return coupling index
	{
	auto ptr { std::find (list.begin(), list.end(), name) } ;
	return ptr != list.end() ? ptr - list.begin() : -1 ;
	}

    Coupling () {}				// Default constructor
    Coupling (char8 name, int st)		// Constructor
	: char8(name), stage(st) {}

    inline static doub		dfltval = 1000;	// Default initial value
    inline static int		ncoupG ;	// # gauge couplings
    static vector<Coupling>	list ;		// Coupling list

    static bool	  update (const vector<Coupling>&) ; // Update list values
    static string values () ;			// Printable values
    static uint	  ncoup  () ;			// # couplings for stage
    static uint	  ncoup  (uint) ;		// # couplings for stage

    friend ostream& operator<< (ostream& stream, const Coupling& coup)
	{ return stream << coup.data() ; }
    } ;

using  Couplings = vector<Coupling> ;
inline Couplings	Coupling::list ;	// Defined Coupling's

struct Factor
    {
    int		indx ;
    doub	exp ;
    } ;

class Coeff : public vector<Factor>
    {
    public:
    using vector::vector ;
    doub operator() () const
	{
	auto&	list { Coupling::list } ;
	doub	ans  { 1.0 } ;
	for (auto& f : *this)
	    if (f.exp) ans *= std::pow(list[f.indx].value, f.exp) ;
	return ans ;
	}
    friend ostream& operator<< (ostream&, const Coeff&) ;
    } ;

class AdjTerm				// ObsPoly times adjustable coupling
    {
    public:
    Coeff	coeff ;			// Adjustable coefficient
    bool	imag  ;			// Imaginary coefficient?
    ObsPoly	poly  ;			// Observable polynomial

    AdjTerm () ;				
    AdjTerm (Coeff& c, ObsPoly& p, bool img = false)	// Construct
	: coeff (c), imag (img), poly (p) {}

    friend ostream& operator<< (ostream&, const vector<AdjTerm>&) ;
    } ;

#endif
