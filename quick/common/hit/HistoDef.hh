#pragma once

#include "Alias.hh"
#include "Cvt.hh"

struct ThetaHistograms {
	std::array<TH2P, 2> hist;

	ThetaHistograms(const A3& theta, const A3& rho) :
		hist{{
			TH2P{"#theta(p_{1}, HI) [mrad]:#theta(p_{2}, HI) [mrad]@Traced by the FOOT",
				theta, theta},
			TH2P{"#rho [mrad]:#theta(p_{1}, p_{2}) [mrad]@Traced by the FOOT",
				theta, rho}
		}}
	{}

	TH2P& operator[](size_t i) noexcept { return hist[i]; }
	const TH2P& operator[](size_t i) const noexcept { return hist[i]; }
};

struct QualityHisto {
	TH2P score, charge;
	QualityHisto(
		u32 index,
		const phy::Nucleus& nuc,
		const A3& score_binning,
		const A3& q_binning,
		const A3& rho_binning
	) : score{fmt::format("((qh_score))#rho [mrad]:Track score [a.u.]@{}{} particle: {}",
				index, mnd::get_order_suffix(index), nuc.chem_to_string(Nucleus::Represent::Rootex)).c_str(),
			score_binning,
			rho_binning
		},
		charge{fmt::format("((qh_charge))#rho [mrad]:Track charge [e]@{}{} particle: {}",
				index, mnd::get_order_suffix(index), nuc.chem_to_string(Nucleus::Represent::Rootex)).c_str(),
			q_binning[0], elem_to_a2(nuc.ChemElem().unwrap()).array(),
			rho_binning
		}
	{}
};
