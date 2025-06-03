#include "gtest/gtest.h"

#include <algorithm>

#include "TiffManagement.hpp"
#include "alignment/Alignment.hpp"

namespace palm_tracer {
//-------------------------------------------------------------------------------------------------
struct AlignTestParams {
	std::string outputPath;
	std::array<std::array<double, 10>, 2> factors;
	int upscale;
	int upscaleMode;
	bool upscaleSource;
	bool spread;
};

//-------------------------------------------------------------------------------------------------
class AlignmentTests : public ::testing::TestWithParam<AlignTestParams> { };

//-------------------------------------------------------------------------------------------------
TEST(AlignmentTests, BaseCreation) { Alignment align; }

//-------------------------------------------------------------------------------------------------
TEST(AlignmentTests, BlankCallWithReference)
{
	Alignment align;

	constexpr size_t Height      = 100, Width = 100, Planes = 10;
	constexpr size_t ImSize      = Height * Width;
	constexpr size_t Size        = ImSize * Planes;
	constexpr size_t Upscale     = 1,
	                 UpscaleMode = 0;
	constexpr bool UpscaleSource = true,
	               Spread        = true;
	const auto HighSNR           = new unsigned short[ImSize],
	           LowSNR            = new unsigned short[ImSize],
	           Input             = new unsigned short[Size],
	           Output            = new unsigned short[Size];

	// Création et Remplissage des vecteurs
	std::fill_n(HighSNR, ImSize, 0);
	std::fill_n(LowSNR, ImSize, 0);
	std::fill_n(Input, Size, 0);
	std::fill_n(Output, Size, 0);

	EXPECT_THROW(align.Align(HighSNR, LowSNR, Input, Output, Height, Width, Planes, Upscale, UpscaleMode, UpscaleSource, Spread),
	             std::runtime_error);


	delete[] HighSNR;
	delete[] LowSNR;
	delete[] Input;
	delete[] Output;
}

//-------------------------------------------------------------------------------------------------
TEST(AlignmentTests, BlankCallWithFactor)
{
	Alignment align;

	constexpr size_t Height      = 100, Width = 100, Planes = 10;
	constexpr size_t ImSize      = Height * Width;
	constexpr size_t Size        = ImSize * Planes;
	constexpr size_t Upscale     = 1,
	                 UpscaleMode = 0;
	constexpr bool UpscaleSource = true,
	               Spread        = true;
	const auto Input             = new unsigned short[Size],
	           Output            = new unsigned short[Size];

	constexpr std::array<std::array<double, 10>, 2> Factors = {};

	// Création et Remplissage des vecteurs
	std::fill_n(Input, Size, 0);
	std::fill_n(Output, Size, 0);

	align.Align(Input, Output, Height, Width, Planes, Factors, Upscale, UpscaleMode, UpscaleSource, Spread);

	delete[] Input;
	delete[] Output;
}

TEST_P(AlignmentTests, AlignmentCore)
{
	const auto& p = GetParam();

	std::vector<unsigned short> input;
	size_t width, height, planes;

	// 1. Charger
	loadTiff3D("C:/Git/PALMTracer-cpp/Tests_CPU/Input/Alignement_Reference.tiff", input, width, height, planes);

	// 2. Allouer
	std::vector<unsigned short> output(input.size(), 0);

	// 3. Algorithme
	Alignment align;
	align.Align(input.data(), output.data(), height, width, planes, p.factors, p.upscale, p.upscaleMode, p.upscaleSource, p.spread);

	// 4. Sauvegarder
	saveTiff3D(p.outputPath.c_str(), output.data(), width, height, planes);

	SUCCEED();
}

INSTANTIATE_TEST_CASE_P(
	TestSuites, AlignmentTests,
	::testing::Values(
		AlignTestParams{ "C:/Git/PALMTracer-cpp/Tests_CPU/Output/Align_1_Blank.tiff",
		{}, 1, 0, true, true
		},
		AlignTestParams{ "C:/Git/PALMTracer-cpp/Tests_CPU/Output/Align_2_Copy.tiff",
		[] {
		std::array<std::array<double, 10>, 2> factors = {};
		factors[0][7] = 1.0;
		factors[1][8] = 1.0;
		return factors;
		}(),
		1, 0, true, true
		},
		AlignTestParams{ "C:/Git/PALMTracer-cpp/Tests_CPU/Output/Align_3_translate_integer.tiff",
		[] {
		std::array<std::array<double, 10>, 2> factors = {};
		factors[0][7] = 1.0;
		factors[0][9] = 25.0;
		factors[1][8] = 1.0;
		factors[1][9] = 50.0;
		return factors;
		}(),
		1, 0, true, true
		},
		AlignTestParams{ "C:/Git/PALMTracer-cpp/Tests_CPU/Output/Align_4_translate_float_spread.tiff",
		[] {
		std::array<std::array<double, 10>, 2> factors = {};
		factors[0][7] = 1.0;
		factors[0][9] = 25.5;
		factors[1][8] = 1.0;
		factors[1][9] = 50.5;
		return factors;
		}(),
		1, 0, true, true
		},
		AlignTestParams{ "C:/Git/PALMTracer-cpp/Tests_CPU/Output/Align_5_translate_float_not_spread.tiff",
		[] {
		std::array<std::array<double, 10>, 2> factors = {};
		factors[0][7] = 1.0;
		factors[0][9] = 25.5;
		factors[1][8] = 1.0;
		factors[1][9] = 50.5;
		return factors;
		}(),
		1, 0, true, false
		}
	));
} // namespace palm_tracer
