#ifndef STR_H
#define STR_H
#include "Symb.h"

#ifdef DELPHI
#include "Geo.h"
#include "List.h"
class Symm ;
#endif

class Str : public string				// Symbol string
    {
    public:
    using iter  = iterator ;
    using citer = const_iterator ;

    Str	()				: string()    {}
    Str	(symb c)			: string(1,c) {}
    Str	(citer p, citer q)		: string(p,q) {}
    Str	(const symb* p, const symb* q)	: string(p,q) {}
    Str	(const string& s) ;

    int		join     (symb) ;
    int		join     (citer, citer) ;
    void	excise   (iter, iter) noexcept ;	
    int		joinends (iter, iter) noexcept ;
    Str&	joinends () { resize (joinends (begin(), end())) ; return *this ; }
    bool	isclosed (citer, citer) const noexcept ;
    bool	isclosed () const { return isclosed (cbegin(), cend()) ; }
    string	print	 (citer, citer) const ;
    string	print    () const ;

    bool	alllinks () const noexcept ;		// No specials?
    int		canon    () ;				// Canonicalize
#ifdef DELPHI
    int		trans    (const Symm&) noexcept ;	// Symmetry tranform
#endif

    static citer nonlink (citer, citer) noexcept ;	// Find non-links
    static bool	 compare (const Str& a, const Str& b) noexcept { return a < b ; }

    static inline bool	dots { false } ;	// print w. symb separators?

    friend ostream& operator<< (ostream&, const Str&) ;

    protected:
    void	validate () const ;			// Validate
    } ;

#ifdef DELPHI
class StrList: public List<Str>			// Indexed list of Str's
    {
    public:
    StrList () { store (Str()) ; }			// Constructor

    void	empty   () { clear() ; map.clear() ; }	// Empty list
    void	purge   (uint lim) { resize (lim) ; }	// Purge list
    GeoTerm	catalog (Str&) ;			// Catalog Str
    numb	store	(const Str&) ;			// Store Str
    ostream&	print	(ostream&, uint) const ;	// Print Str
    ostream&	print	(ostream&) const ;		// Print list

    static StrList	list  ;				// Stored Str's
    } ;

inline StrList		StrList::list ;			// Stored Str's
#endif

#endif
