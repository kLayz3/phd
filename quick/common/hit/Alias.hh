#pragma once

#include "monad/accessories/primitives.hxx"

#include "util/CLI.h"
#include "util/MacroHelpers.h"
#include "util/Option.hxx"
#include "util/PrettyHisto.h"
#include "util/MPhysics.h"
#include "util/MacroHelpers.h"
#include "util/Interval.hxx"
#include "util/TextUtils.h"

using phy::AtomicNumber, phy::Nucleus, phy::RhoExpressionType;
using Interval = mnd::Interval<f64>;

template<typename T>
using Option = mnd::Option<T>;
constexpr auto None = mnd::None;

using namespace ROOT;
using namespace ROOT::Experimental;
using namespace indicators;

using namespace mnd::col;
using namespace mnd::col::literals;
using namespace mnd::geom;

using namespace phy::literals;

namespace fs = std::filesystem;
using namespace std::string_view_literals;

inline constexpr mnd::col::RGBA DEFAULT_FILL_COL_EX = 0x91E965_c + 0.77_o;
