#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <numbers>
#include <numeric>

#include "Structs.hpp"
#include "signal_processing/Matrix.hpp"
#include "tracking/Tracks.hpp"

namespace palm_tracer::tracking {
// Tolérance relative (scale) + plancher absolu (abs_floor) pour valeurs ~0
inline double RelAbsTol(const double ref, const double scale = 1e-9, const double abs_floor = 1e-12) { return std::max(abs_floor, std::abs(ref) * scale); }


#pragma region Tracking
//-------------------------------------------------------------------------------------------------
TEST(TracksTests, Tracking)
{
	const std::vector<double> InitialPoints = {
		// Plan 3
		1, 3, 0.0, 0.0,   // track 1 -> 4.
		2, 3, 10.0, 10.0, // seul, pas de correspondance.
		3, 3, 5.0, 5.0,   // conflit vers 6, mais perd contre 4.

		// Plan 4
		4, 4, 0.2, 0.0, // proche de 1 et 3, gagne avec 1.
		5, 4, 0.6, 0.0, // aussi proche de 1, mais 1 déjà utilisé.
		6, 4, 5.2, 5.0, // proche de 3 -> track 3.

		// Plan 6 : discontinuité, plan 5 vide
		7, 6, 0.3, 0.0,   // pas relié à 4/5, car plan 5 vide.
		8, 6, 20.0, 20.0, // seul.

		// Plan 7
		9, 7, 0.4, 0.0,   // relié à 7.
		10, 7, 20.2, 20.0 // relié à 8.
	};

	const std::vector<uint64_t> Ref = {
		1, 1, //		1->4
		2, 2, // 2 seul. |
		3, 3, //		 |	3->6
		4, 1, //		1->4 |
		5, 4, // 5 seul.	 |
		6, 3, //			3->6
		7, 5, //				7->9
		8, 6, //		8->10	 |
		9, 5, //		  |		7->9
		10, 6 //		8->10
	};

	constexpr size_t N = 10;
	std::vector<uint64_t> output(N * 2, 0);
	Tracks::Tracking(InitialPoints.data(), output.data(), N, 1);
	for (size_t i = 0; i < N * 2; ++i) { EXPECT_EQ(output[i], Ref[i]); }
}
#pragma endregion Tracking

#pragma region BlinkingReconnection
//-------------------------------------------------------------------------------------------------
TEST(TracksTests, BlinkingReconnection)
{
	const std::vector<double> InitialTracks = {
		1, 1, 1, 1, 1, 1, 1, 1, 1, 99, 2, 1, 1, 1, 2, 2,
		2, 1, 3, 6, 1, 1, 3, 3, 2, 2, 4, 6, 1, 1, 4, 4,
		3, 3, 5, 4, 1, 1, 5, 5, 3, 4, 6, 4, 1, 1, 6, 6,
		4, 3, 7, 5, 1, 1, 7, 7, 4, 4, 8, 5, 1, 1, 8, 8,
		5, 5, 9, 4, 1, 1, 9, 9, 5, 6, 10, 4, 1, 1, 10, 10,
		6, 11, 11, 1, 1, 1, 11, 11, 6, 12, 12, 1, 1, 1, 12, 12,
		7, 16, 13, 5, 1, 1, 13, 13, 7, 17, 14, 5, 1, 1, 14, 14,
		8, 31, 15, 1, 1, 1, 15, 15, 8, 32, 16, 1, 1, 1, 16, 16,
		9, 36, 17, 9, 1, 1, 17, 17, 9, 37, 18, 9, 1, 1, 18, 18
	};

	const std::array Ref = {
		std::vector<double>{
			1, 1, 1, 1, 1, 1, 1, 1, 1, 99, 2, 1, 1, 1, 2, 2,
			2, 1, 3, 6, 1, 1, 3, 3, 2, 2, 4, 6, 1, 1, 4, 4,
			2, 3, 7, 5, 1, 1, 7, 7, 2, 4, 8, 5, 1, 1, 8, 8,
			2, 5, 9, 4, 1, 1, 9, 9, 2, 6, 10, 4, 1, 1, 10, 10,
			3, 3, 5, 4, 1, 1, 5, 5, 3, 4, 6, 4, 1, 1, 6, 6,
			4, 11, 11, 1, 1, 1, 11, 11, 4, 12, 12, 1, 1, 1, 12, 12,
			5, 16, 13, 5, 1, 1, 13, 13, 5, 17, 14, 5, 1, 1, 14, 14,
			6, 31, 15, 1, 1, 1, 15, 15, 6, 32, 16, 1, 1, 1, 16, 16,
			7, 36, 17, 9, 1, 1, 17, 17, 7, 37, 18, 9, 1, 1, 18, 18
		},
		std::vector<double>{
			1, 1, 1, 1, 1, 1, 1, 1, 1, 99, 2, 1, 1, 1, 2, 2,
			2, 1, 3, 6, 1, 1, 3, 3, 2, 2, 4, 6, 1, 1, 4, 4,
			2, 3, 7, 5, 1, 1, 7, 7, 2, 4, 8, 5, 1, 1, 8, 8,
			2, 5, 9, 4, 1, 1, 9, 9, 2, 6, 10, 4, 1, 1, 10, 10,
			3, 3, 5, 4, 1, 1, 5, 5, 3, 4, 6, 4, 1, 1, 6, 6,
			4, 11, 11, 1, 1, 1, 11, 11, 4, 12, 12, 1, 1, 1, 12, 12,
			4, 16, 13, 5, 1, 1, 13, 13, 4, 17, 14, 5, 1, 1, 14, 14,
			5, 31, 15, 1, 1, 1, 15, 15, 5, 32, 16, 1, 1, 1, 16, 16,
			6, 36, 17, 9, 1, 1, 17, 17, 6, 37, 18, 9, 1, 1, 18, 18
		},
		std::vector<double>{
			1, 1, 1, 1, 1, 1, 1, 1, 1, 99, 2, 1, 1, 1, 2, 2,
			2, 1, 3, 6, 1, 1, 3, 3, 2, 2, 4, 6, 1, 1, 4, 4,
			2, 3, 7, 5, 1, 1, 7, 7, 2, 4, 8, 5, 1, 1, 8, 8,
			2, 5, 9, 4, 1, 1, 9, 9, 2, 6, 10, 4, 1, 1, 10, 10,
			3, 3, 5, 4, 1, 1, 5, 5, 3, 4, 6, 4, 1, 1, 6, 6,
			4, 11, 11, 1, 1, 1, 11, 11, 4, 12, 12, 1, 1, 1, 12, 12,
			4, 16, 13, 5, 1, 1, 13, 13, 4, 17, 14, 5, 1, 1, 14, 14,
			5, 31, 15, 1, 1, 1, 15, 15, 5, 32, 16, 1, 1, 1, 16, 16,
			5, 36, 17, 9, 1, 1, 17, 17, 5, 37, 18, 9, 1, 1, 18, 18
		}
	};

	const size_t Size            = InitialTracks.size();
	constexpr size_t MaxDuration = 4;
	constexpr double MaxSpeed    = 2;
	Tracks tracks;
	tracks.LoadTracks(InitialTracks.data(), 18, 1);
	std::cout << " Initial Tracks : \n" << tracks << "\n";

	std::vector<double> output(Size, 0);
	for (size_t mode = 0; mode < 3; ++mode) {
		tracks.BlinkingReconnection(mode, MaxDuration, MaxSpeed);
		std::cout << " Reconnected Tracks (" << mode << ", " << MaxDuration << ", " << MaxSpeed << ") : \n" << tracks << "\n";
		tracks.FillOutput(output.data());
		for (size_t i = 0; i < Size; ++i) { EXPECT_DOUBLE_EQ(output[i], Ref[mode][i]); }
	}
}
#pragma endregion BlinkingReconnection

#pragma region Analyses
//-------------------------------------------------------------------------------------------------
TEST(TracksTests, MSD)
{
	const std::vector<double> InitialTracks = {
		1, 1, 1, 1, 1, 1, 1, 1,
		1, 5, 2, 2, 1, 1, 2, 2,

		2, 1, 3, 1, 1, 1, 3, 3,
		2, 2, 4, 2, 2, 1, 4, 4,
		2, 3, 5, 3, 0, 3, 7, 7,
		2, 4, 6, 7, 4, 5, 8, 8,

		3, 1, 7, 1, 1, 1, 11, 11,
		3, 2, 8, 3, 1, 1, 12, 12,
		3, 6, 9, 8, 1, 1, 13, 13,
		3, 7, 10, 2, 1, 1, 14, 14,
	};
	const std::vector<std::vector<double>> Ref = {
		{1, -1, -1, -1, 1},
		{2, 15.6666667, 27, 61},
		{3, 20, -1, -1, 25, 25, 1},
	};
	Tracks tracks;
	tracks.LoadTracks(InitialTracks.data(), 10, 1);
	const auto Res = tracks.ComputeAllMSD();
	for (size_t i = 0; i < Ref.size(); ++i) { for (size_t j = 0; j < Ref.size(); ++j) { EXPECT_NEAR(Res[i][j], Ref[i][j], 1e-5); } }

	// Print
	matrix::PrintMatrix(Res);
}

//-------------------------------------------------------------------------------------------------
TEST(TracksTests, InstantDiffusion)
{
	const std::vector<double> InitialTracks = {
		1, 1, 1, 1, 1, 1, 1, 1,
		1, 2, 2, 2, 2, 2, 2, 2,
		1, 3, 3, 3, 3, 3, 3, 3,
		1, 4, 4, 4, 4, 4, 4, 4,
	};
	const std::vector<std::vector<double>> Ref = {{1, 30, 30}};
	Tracks tracks;
	tracks.LoadTracks(InitialTracks.data(), 4, 1);
	constexpr ComputesParams Cp = {.mode = fit_mode::linear, .fitLength = 2, .is3D = true, .pixelSize = 0.160, .exposureTime = 0.05};
	const auto Res              = tracks.ComputeAllInstantDiffusion(Cp);

	for (size_t i = 0; i < Ref.size(); ++i) { for (size_t j = 0; j < Ref[i].size(); ++j) { EXPECT_DOUBLE_EQ(Res[i][j], Ref[i][j]); } }

	// Print
	matrix::PrintMatrix(Res);
}

TEST(TracksTests, ComputeAllFit)
{
	const std::vector<double> InitialTracks = {
		1, 1, 1, 1, 1, 1, 1, 1,
		1, 2, 2, 2, 2, 2, 2, 2,
		1, 3, 3, 3, 3, 3, 3, 3,
		1, 4, 4, 4, 4, 4, 4, 4,
	};
	const std::vector<std::vector<std::vector<double>>> Ref = {
		{{1, 4, 10, 30, -6, 1, 40, -10, 0.979592}},                                                  // linear
		{{1, 4, 10, 30, -6, 1, 2, 3, 1, 34.641016}},                                                 // power
		{{1, 4, 10, 30, -6, 1, 29012085.510261, 48353453.768656, -4.217218, 0.979592, 4664.660863}}, // exponential
	};
	Tracks tracks;
	tracks.LoadTracks(InitialTracks.data(), 4, 1);
	const std::vector Modes = {fit_mode::linear, fit_mode::power, fit_mode::exponential};
	for (size_t i = 0; i < Modes.size(); ++i) {
		const ComputesParams Cp = {.mode = Modes[i], .fitLength = 2, .is3D = true, .pixelSize = 0.160, .exposureTime = 0.05};
		std::cout << "params : " << Cp << " : \n";
		const auto Res = tracks.ComputeAllFitMetrics(Cp);
		for (size_t j = 0; j < Ref[i].size(); ++j) {
			for (size_t k = 0; k < Ref[i][j].size(); ++k) {
				// À cause de Mac, on va permettre une plus grande tolerance dans la comparaison (un pourcentage de la valeur en gros).
				const double Tol = RelAbsTol(Res[j][k], 1e-3, 1e-4);
				EXPECT_NEAR(Res[j][k], Ref[i][j][k], Tol);
			}
		}
		// Print
		matrix::PrintMatrix(Res);
	}
}
#pragma endregion Analyses
} // namespace palm_tracer::tracking
