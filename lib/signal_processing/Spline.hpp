///-------------------------------------------------------------------------------------------------
///
/// \file Spline.hpp
/// <summary>Classe de calibration de la spline pour l'ajustement.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.0.
/// \date 16/05/2025.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
/// \remarks Ce code est basé sur celui de SMAP <a href="https://github.com/jries/SMAP">github.com/jries/SMAP</a>.
///
///-------------------------------------------------------------------------------------------------

#pragma once
#include <string>
#include <vector>

#include "Structs.hpp"

namespace palm_tracer {
/// <summary>Classe de calibration de la spline pour l'ajustement.</summary>
class Spline {
public:
	Coord3D dim_{}, beadDim_{}, midBead_{}, smallBeadDim_{};

	size_t imSize_{},
	       stackSize_{},
	       beadImSize_{},
	       beadSize_{},
	       smallBeadImSize_{},
	       smallBeadSize_{},

	       distanceHalf_{},
	       dz_{},
	       smoothZ_{};

	std::vector<size_t> smallXIndices_, smallZIndices_, zIndices_;

	Spline()  = default;
	~Spline() = default;

	void Calibrate(const uint16_t* stack, const std::vector<Coord>& beads, const Coord3D& size, size_t roi, size_t distance, size_t dz, size_t smoothZ);

	void Load(const std::string& filename);

	void Save(const std::string& filename);

	// Future protected
	void SetMembers(const Coord3D& dim, size_t roi, size_t distance, size_t dz, size_t smoothZ);

	std::vector<std::vector<double>> ExtractBeads(const uint16_t* stack, const std::vector<Coord>& beads) const;

	std::vector<double> GetPSF(std::vector<std::vector<double>>& beads) const;

	std::vector<Vec3> Align(const std::vector<double>& ref, std::vector<std::vector<double>>& beads, bool smallZ = false) const;

	[[nodiscard]] std::vector<std::vector<double>> SoftNormalization(const std::vector<std::vector<double>>& beads) const;

	void GetOverlap(const std::vector<std::vector<double>>& beads, const std::vector<Vec3>& shift, std::vector<double>& weights,
	                double& norm, bool smallZ = false) const;

	void GetBSpline(std::vector<double> psf);

protected:
};
} // namespace palm_tracer
