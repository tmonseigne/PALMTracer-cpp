#include "gtest/gtest.h"

#include <numeric>

#include "signal_processing/Interpolation.hpp"
#include "signal_processing/Matrix.hpp"


namespace palm_tracer {
constexpr auto MODE        = interpolation_mode::trilinear;
constexpr auto CROP        = true;
constexpr std::array MODES = {interpolation_mode::trilinear, interpolation_mode::cubic, interpolation_mode::cubic_weight};
constexpr std::array CROPS = {true, false};

//-------------------------------------------------------------------------------------------------
TEST(InterpolationTests, ZoomFactor)
{
	const Interpolation3D Interp(MODE, CROP);
	// Matrice 3x4x5 = 60 valeurs
	constexpr Coord3D Size = {.x = 3, .y = 4, .z = 5};
	Coord3D newSize{};
	std::vector<double> volume(60);
	std::iota(volume.begin(), volume.end(), 1); // valeurs 1 à 60

	const auto Zoomed0 = Interp.Zoom(volume, Size, 0, newSize);
	EXPECT_EQ(Zoomed0.size(), volume.size());
	for (size_t i = 0; i < Zoomed0.size(); ++i) { EXPECT_DOUBLE_EQ(Zoomed0[i], volume[i]); }

	const auto Zoomed1 = Interp.Zoom(volume, Size, 1, newSize);
	EXPECT_EQ(Zoomed1.size(), 5 * 7 * 9); // (3-1)*2+1=5, (4-1)*2+1=7, (5-1)*2+1=9

	const std::vector Ref1 = {
		1.0000, 1.5000, 2.0000, 2.5000, 3.0000, 2.5000, 3.0000, 3.5000, 4.0000, 4.5000,
		4.0000, 4.5000, 5.0000, 5.5000, 6.0000, 5.5000, 6.0000, 6.5000, 7.0000, 7.5000,
		7.0000, 7.5000, 8.0000, 8.5000, 9.0000, 8.5000, 9.0000, 9.5000, 10.0000, 10.5000,
		10.0000, 10.5000, 11.0000, 11.5000, 12.0000,

		7.0000, 7.5000, 8.0000, 8.5000, 9.0000, 8.5000, 9.0000, 9.5000, 10.0000, 10.5000,
		10.0000, 10.5000, 11.0000, 11.5000, 12.0000, 11.5000, 12.0000, 12.5000, 13.0000, 13.5000,
		13.0000, 13.5000, 14.0000, 14.5000, 15.0000, 14.5000, 15.0000, 15.5000, 16.0000, 16.5000,
		16.0000, 16.5000, 17.0000, 17.5000, 18.0000,

		13.0000, 13.5000, 14.0000, 14.5000, 15.0000, 14.5000, 15.0000, 15.5000, 16.0000, 16.5000,
		16.0000, 16.5000, 17.0000, 17.5000, 18.0000, 17.5000, 18.0000, 18.5000, 19.0000, 19.5000,
		19.0000, 19.5000, 20.0000, 20.5000, 21.0000, 20.5000, 21.0000, 21.5000, 22.0000, 22.5000,
		22.0000, 22.5000, 23.0000, 23.5000, 24.0000,

		19.0000, 19.5000, 20.0000, 20.5000, 21.0000, 20.5000, 21.0000, 21.5000, 22.0000, 22.5000,
		22.0000, 22.5000, 23.0000, 23.5000, 24.0000, 23.5000, 24.0000, 24.5000, 25.0000, 25.5000,
		25.0000, 25.5000, 26.0000, 26.5000, 27.0000, 26.5000, 27.0000, 27.5000, 28.0000, 28.5000,
		28.0000, 28.5000, 29.0000, 29.5000, 30.0000,

		25.0000, 25.5000, 26.0000, 26.5000, 27.0000, 26.5000, 27.0000, 27.5000, 28.0000, 28.5000,
		28.0000, 28.5000, 29.0000, 29.5000, 30.0000, 29.5000, 30.0000, 30.5000, 31.0000, 31.5000,
		31.0000, 31.5000, 32.0000, 32.5000, 33.0000, 32.5000, 33.0000, 33.5000, 34.0000, 34.5000,
		34.0000, 34.5000, 35.0000, 35.5000, 36.0000,

		31.0000, 31.5000, 32.0000, 32.5000, 33.0000, 32.5000, 33.0000, 33.5000, 34.0000, 34.5000,
		34.0000, 34.5000, 35.0000, 35.5000, 36.0000, 35.5000, 36.0000, 36.5000, 37.0000, 37.5000,
		37.0000, 37.5000, 38.0000, 38.5000, 39.0000, 38.5000, 39.0000, 39.5000, 40.0000, 40.5000,
		40.0000, 40.5000, 41.0000, 41.5000, 42.0000,

		37.0000, 37.5000, 38.0000, 38.5000, 39.0000, 38.5000, 39.0000, 39.5000, 40.0000, 40.5000,
		40.0000, 40.5000, 41.0000, 41.5000, 42.0000, 41.5000, 42.0000, 42.5000, 43.0000, 43.5000,
		43.0000, 43.5000, 44.0000, 44.5000, 45.0000, 44.5000, 45.0000, 45.5000, 46.0000, 46.5000,
		46.0000, 46.5000, 47.0000, 47.5000, 48.0000,

		43.0000, 43.5000, 44.0000, 44.5000, 45.0000, 44.5000, 45.0000, 45.5000, 46.0000, 46.5000,
		46.0000, 46.5000, 47.0000, 47.5000, 48.0000, 47.5000, 48.0000, 48.5000, 49.0000, 49.5000,
		49.0000, 49.5000, 50.0000, 50.5000, 51.0000, 50.5000, 51.0000, 51.5000, 52.0000, 52.5000,
		52.0000, 52.5000, 53.0000, 53.5000, 54.0000,

		49.0000, 49.5000, 50.0000, 50.5000, 51.0000, 50.5000, 51.0000, 51.5000, 52.0000, 52.5000,
		52.0000, 52.5000, 53.0000, 53.5000, 54.0000, 53.5000, 54.0000, 54.5000, 55.0000, 55.5000,
		55.0000, 55.5000, 56.0000, 56.5000, 57.0000, 56.5000, 57.0000, 57.5000, 58.0000, 58.5000,
		58.0000, 58.5000, 59.0000, 59.5000, 60.0000
	};
	for (size_t i = 0; i < Zoomed0.size(); ++i) { EXPECT_DOUBLE_EQ(Zoomed1[i], Ref1[i]); }


	const auto Zoomed2 = Interp.Zoom(volume, Size, 2, newSize);
	EXPECT_EQ(Zoomed2.size(), 9 * 13 * 17); // (3-1)*2+1=5, (4-1)*2+1=7, (5-1)*2+1=9

	const auto Zoomed3 = Interp.Zoom(volume, Size, 3, newSize);
	EXPECT_EQ(Zoomed3.size(), 25 * 17 * 33);

	const auto Zoomed4 = Interp.Zoom(volume, Size, 4, newSize);
	EXPECT_EQ(Zoomed4.size(), 49 * 33 * 65);
}

//-------------------------------------------------------------------------------------------------
TEST(InterpolationTests, ShiftInsideBounds)
{
	const Interpolation3D Interp(MODE, CROP);
	constexpr Coord3D Size = {.x = 3, .y = 4, .z = 5};
	std::vector<double> volume(60);
	std::iota(volume.begin(), volume.end(), 1);

	constexpr Vec3 Shift  = {.x = 0.15, .y = 0.25, .z = 0.5};
	const auto Shifted    = Interp.Shift(volume, Size, Shift);
	const std::vector Ref = {
		0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.0, 0.0, 0.0, 0.0, 10.1, 11.1, 0.0, 13.1, 14.1, 0.0, 16.1, 17.1,
		0.0, 0.0, 0.0, 0.0, 22.1, 23.1, 0.0, 25.1, 26.1, 0.0, 28.1, 29.1,
		0.0, 0.0, 0.0, 0.0, 34.1, 35.1, 0.0, 37.1, 38.1, 0.0, 40.1, 41.1,
		0.0, 0.0, 0.0, 0.0, 46.1, 47.1, 0.0, 49.1, 50.1, 0.0, 52.1, 53.1,
	};

	EXPECT_EQ(Shifted.size(), 60);
	for (size_t i = 0; i < Shifted.size(); ++i) { EXPECT_DOUBLE_EQ(Shifted[i], Ref[i]); }
}

//-------------------------------------------------------------------------------------------------
TEST(InterpolationTests, ShiftOutOfBounds)
{
	const Interpolation3D Interp(MODE, CROP);
	constexpr Coord3D Size = {.x = 3, .y = 4, .z = 5};
	std::vector<double> volume(60);
	std::iota(volume.begin(), volume.end(), 1);

	constexpr Vec3 Shift = {.x = 3.0, .y = 4.0, .z = 5.0}; // shift trop grand, tout doit être à 0.
	const auto Shifted    = Interp.Shift(volume, Size, Shift);

	for (const double V : Shifted) { EXPECT_DOUBLE_EQ(V, 0.0); }
}


//-------------------------------------------------------------------------------------------------
TEST(InterpolationTests, InterpolateShifted)
{
	constexpr Coord3D Size = {.x = 3, .y = 4, .z = 5};
	Coord3D newSize{};
	const std::vector Shifted = {
		0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.0, 0.0, 0.0, 0.0, 10.1, 11.1, 0.0, 13.1, 14.1, 0.0, 16.1, 17.1,
		0.0, 0.0, 0.0, 0.0, 22.1, 23.1, 0.0, 25.1, 26.1, 0.0, 28.1, 29.1,
		0.0, 0.0, 0.0, 0.0, 34.1, 35.1, 0.0, 37.1, 38.1, 0.0, 40.1, 41.1,
		0.0, 0.0, 0.0, 0.0, 46.1, 47.1, 0.0, 49.1, 50.1, 0.0, 52.1, 53.1,
	};

	const std::vector<double> MatlabRef = {
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0,

		0, 0, 0, 0, 0, 0, 1.6845703125, 2.7734375, 3.2666015625, 3.1640625,
		0, 2.9296875, 4.8125, 5.6484375, 5.4375, 0, 3.62548828125, 5.93359375, 6.92431640625, 6.59765625,
		0, 4.1015625, 6.6875, 7.7578125, 7.3125, 0, 4.6875, 7.625, 8.8125, 8.25,
		0, 5.2734375, 8.5625, 9.8671875, 9.1875,

		0, 0, 0, 0, 0, 0, 3.6328125, 5.9375, 6.9140625, 6.5625,
		0, 6.1875, 10.1, 11.7375, 11.1, 0, 7.39453125, 12.04375, 13.94765625, 13.10625,
		0, 8.0625, 13.1, 15.1125, 14.1, 0, 9, 14.6, 16.8, 15.6,
		0, 9.9375, 16.1, 18.4875, 17.1,

		0, 0, 0, 0, 0, 0, 5.91064453125, 9.58984375, 11.03759765625, 10.25390625,
		0, 9.85546875, 15.98125, 18.37734375, 17.04375, 0, 11.343017578125, 18.374609375, 21.094775390625, 19.503515625,
		0, 11.84765625, 19.16875, 21.96328125, 20.23125, 0, 12.84375, 20.7625, 23.75625, 21.825,
		0, 13.83984375, 22.35625, 25.54921875, 23.41875,

		0, 0, 0, 0, 0, 0, 8.3203125, 13.4375, 15.3515625, 14.0625,
		0, 13.6875, 22.1, 25.2375, 23.1, 0, 15.36328125, 24.79375, 28.29140625, 25.85625,
		0, 15.5625, 25.1, 28.6125, 26.1, 0, 16.5, 26.6, 30.3, 27.6,
		0, 17.4375, 28.1, 31.9875, 29.1,

		0, 0, 0, 0, 0, 0, 10.6640625, 17.1875, 19.5703125, 17.8125,
		0, 17.4375, 28.1, 31.9875, 29.1, 0, 19.34765625, 31.16875, 35.46328125, 32.23125,
		0, 19.3125, 31.1, 35.3625, 32.1, 0, 20.25, 32.6, 37.05, 33.6,
		0, 21.1875, 34.1, 38.7375, 35.1,

		0, 0, 0, 0, 0, 0, 13.0078125, 20.9375, 23.7890625, 21.5625,
		0, 21.1875, 34.1, 38.7375, 35.1, 0, 23.33203125, 37.54375, 42.63515625, 38.60625,
		0, 23.0625, 37.1, 42.1125, 38.1, 0, 24, 38.6, 43.8, 39.6,
		0, 24.9375, 40.1, 45.4875, 41.1,

		0, 0, 0, 0, 0, 0, 15.3515625, 24.6875, 28.0078125, 25.3125,
		0, 24.9375, 40.1, 45.4875, 41.1, 0, 27.31640625, 43.91875, 49.80703125, 44.98125,
		0, 26.8125, 43.1, 48.8625, 44.1, 0, 27.75, 44.6, 50.55, 45.6,
		0, 28.6875, 46.1, 52.2375, 47.1,

		0, 0, 0, 0, 0, 0, 17.6953125, 28.4375, 32.2265625, 29.0625,
		0, 28.6875, 46.1, 52.2375, 47.1, 0, 31.30078125, 50.29375, 56.97890625, 51.35625,
		0, 30.5625, 49.1, 55.6125, 50.1, 0, 31.5, 50.6, 57.3, 51.6,
		0, 32.4375, 52.1, 58.9875, 53.1
	};

	for (const auto M : MODES) {
		for (const auto C : CROPS) {
			const Interpolation3D Interp(M, C);
			const auto Hd    = Interp.Zoom(Shifted, Size, 1, newSize);
			const double Rms = matrix::RmsDifference(Hd, MatlabRef);
			std::cout << "Rms (Mode " << static_cast<int>(M) << ", Crop " << C << ") = " << Rms << "\n";
		}
	}

	const Interpolation3D Interp(MODE, CROP);
	const auto Hd = Interp.Zoom(Shifted, Size, 1, newSize);
	EXPECT_EQ(Hd.size(), MatlabRef.size());
	const double Rms = matrix::RmsDifference(Hd, MatlabRef);
	std::cout << "Rms = " << Rms << "\n";

	EXPECT_TRUE(false) << "Matlab utilise une autre interpolation lorsque des 0 sont présents.";
	//for (size_t i = 0; i < Hd.size(); ++i) { EXPECT_DOUBLE_EQ(Hd[i], MatlabRef[i]); }
}

//-------------------------------------------------------------------------------------------------
TEST(InterpolationTests, SubpixelMaxInterp3D)
{
	constexpr Coord3D Size = {.x = 3, .y = 3, .z = 3};
	std::vector volume(Size.x * Size.y * Size.z, 0.0);

	// Coordonnées du maximum entre les voxels (1,1,1) et (2,2,2)
	volume[(1 * Size.y + 1) * Size.x + 1] = 1.0;
	volume[(2 * Size.y + 2) * Size.x + 2] = 8.0; // maximum, mais non aligné avec grille

	constexpr Vec3 Start   = {.x = 1.5, .y = 1.5, .z = 1.5};
	constexpr double Delta = 0.05, Window = 1.0;

	const auto Shift = Interpolation3D::SubpixelMax(volume, Size, Start, Delta, Window);
	const auto Res   = Start + Shift;
	// Attendu : le maximum doit se situer autour de (2,2,2).
	EXPECT_DOUBLE_EQ(Res.x, 2.0);
	EXPECT_DOUBLE_EQ(Res.y, 2.0);
	EXPECT_DOUBLE_EQ(Res.z, 2.0);
}

//-------------------------------------------------------------------------------------------------
TEST(InterpolationTests, GetShift3D)
{
	const Interpolation3D Interp(MODE, CROP);
	constexpr Coord3D Size = {.x = 3, .y = 4, .z = 5};
	std::vector<double> volume(60);
	std::iota(volume.begin(), volume.end(), 1);
	constexpr Vec3 Shift = {.x = 0.15, .y = 0.25, .z = 0.5};
	const auto Shifted    = Interp.Shift(volume, Size, Shift);
	//const std::vector Shifted = {
	//	0.0, 0.0, 0.0,  0.0, 0.0,  0.0,   0.0, 0.0,  0.0,  0.0, 0.0,  0.0,
	//	0.0, 0.0, 0.0,  0.0, 10.1, 11.1,  0.0, 13.1, 14.1, 0.0, 16.1, 17.1,
	//	0.0, 0.0, 0.0,  0.0, 22.1, 23.1,  0.0, 25.1, 26.1, 0.0, 28.1, 29.1,
	//	0.0, 0.0, 0.0,  0.0, 34.1, 35.1,  0.0, 37.1, 38.1, 0.0, 40.1, 41.1,
	//	0.0, 0.0, 0.0,  0.0, 46.1, 47.1,  0.0, 49.1, 50.1, 0.0, 52.1, 53.1,
	//};
	//constexpr Vec3 MatLabShift = {.x = 0.0375, .y = 0.0375, .z = 0}; // interpolated shifted matrix result is different
	constexpr Vec3 Ref = {.x = 0, .y = 0, .z = 0}; // Résultat avec mon interpolation

	const auto Res = Interp.GetShift(volume, Shifted, Size);
	EXPECT_DOUBLE_EQ(Res.x, Ref.x);
	EXPECT_DOUBLE_EQ(Res.y, Ref.y);
	EXPECT_DOUBLE_EQ(Res.z, Ref.z);
	EXPECT_TRUE(false) << "Matlab L'interpolation d'une matrice contenant des 0 est différente donc ce test échoue également.";
}


//-------------------------------------------------------------------------------------------------
// A petite dimension, l'interpolation lineaire fonctionne comme sous Matlab sans probleme même avec des 0.
TEST(InterpolationTests, NonLinearMatrix)
{
	constexpr Coord3D Size           = {.x = 3, .y = 3, .z = 2};
	const std::vector<double> Volume = {
		0, 2, 1,
		3, 5, 4,
		2, 0, 1,

		7, 8, 0,
		6, 10, 0,
		5, 7, 0
	};
	for (const auto M : MODES) {
		for (const auto C : CROPS) {
			Coord3D newSize{};
			const Interpolation3D Interp(M, C);
			const auto Zoomed = Interp.Zoom(Volume, Size, 1, newSize);
			std::cout << "==================================================\n";
			std::cout << "Mode " << static_cast<int>(M) << ", Crop " << C << "\n";
			matrix::Print(Zoomed, newSize);
			constexpr Vec3 Shift = {.x = 0.15, .y = 0.25, .z = 0.5};
			const auto Shifted   = Interp.Shift(Volume, Size, Shift);
			matrix::Print(Shifted, Size);
		}
	}
}
} // namespace palm_tracer
