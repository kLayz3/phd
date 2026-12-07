#pragma once

#include "Alias.hh"

constexpr Interval elem_to_a2(AtomicNumber e) {
	switch(e) {
		case AtomicNumber::H:  return Interval{0.60, 1.70};
		case AtomicNumber::He: return Interval{1.80, 2.80};
		case AtomicNumber::Li: return Interval{2.80, 3.55};
		case AtomicNumber::Be: return Interval{3.55, 4.65};
		case AtomicNumber::B:  return Interval{4.65, 5.40};
		case AtomicNumber::C:  return Interval{5.40, 6.50};
		case AtomicNumber::N:  return Interval{6.50, 7.50};
		default: MND_THROW("elem_to_a2: bad atomic number?");
	}
	return Interval{};
}


