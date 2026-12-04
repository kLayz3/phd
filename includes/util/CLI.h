#pragma once

#include "magic_enum/magic_enum.hpp"

#include <algorithm>
#include <iterator>
#include <ostream>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>

#define CLI11_ENABLE_EXTRA_VALIDATORS 1
#include "cli/CLI11.hpp"

#include "monad/accessories/typedefs.hxx"
#include "monad/accessories/formatting.hxx"
#include "monad/accessories/meta.hxx"

#include "util/Option.hxx"
#include "util/FromChars.h"

using DisplayDefault = mnd::BinaryOpt;

namespace mnd::cli::detail {

struct State {
	bool authoritative_seen = false;
	bool current_is_authoritative = false;
	bool current_is_append = false;
};

inline constexpr char auth_sym = '!';
inline constexpr char append_sym = '+';

constexpr bool has_conflicting_prefixes(std::string_view input) noexcept {
	return input.size() >= 2 &&
		((input[0] == auth_sym && input[1] == append_sym) ||
		 (input[0] == append_sym && input[1] == auth_sym));
}

/* For formatting, default to the fmt:: formnatter.
 * Else, for cases where it's not compiled-in
 * go to CLI::detail::to_string which internally uses
 * the ostream& operator<<(const T& ) overload. */
template<typename T>
decltype(auto) format_value(const T& value) {
	if constexpr(fmt::is_formattable<T>::value)
		return (value);
	else
		return std::string(CLI::detail::to_string(value));
}

template<typename Map>
Map parse_map(const std::string& input, const std::string& name, std::array<char, 2> seps, Map parsed) {
	using K = typename Map::key_type;
	using V = typename Map::mapped_type;

	auto fail = [&name](std::string message) {
		throw CLI::ValidationError(name, std::move(message));
	};

	/* Reject empty fields, including trailing separators. */
	auto split = [&fail](const std::string& text, char sep) {
		if(text.empty() || text.back() == sep)
			fail("Empty field in map argument.");

		std::vector<std::string> parts;
		std::istringstream stream{text};

		for(std::string part; std::getline(stream, part, sep);) {
			if(part.empty())
				fail("Empty field in map argument.");

			parts.push_back(std::move(part));
		}

		return parts;
	};

	for(const auto& entry : split(input, seps[1])) {
		const auto kv_sep_it = entry.find(seps[0]);

		if(kv_sep_it == std::string::npos || kv_sep_it == 0 || kv_sep_it + 1 == entry.size()
			|| entry.find(seps[0], kv_sep_it + 1) != std::string::npos
		) {
			fail(std::string{"Expected KEY"}
				+ seps[0] + "VALUE in '" + entry + "' without additional delimiters.");
		}

		const auto key_text = entry.substr(0, kv_sep_it);

		K key{};
		V value{};

		if constexpr(std::is_enum_v<K>) {
			const auto converted = magic_enum::enum_cast<K>(key_text);
			if(!converted)
				fail("Invalid map key '" + key_text + "'.");

			key = *converted;
		} else {
			if(!CLI::detail::lexical_cast(key_text, key))
				fail("Invalid map key '" + key_text + "'.");
		}

		if constexpr(std::is_same_v<V, std::string>) {
			value = entry.substr(kv_sep_it + 1);
		} else {
			const auto values = split(entry.substr(kv_sep_it + 1), ',');

			/* Explicitly require every array element. */
			if constexpr(mnd::meta::is_an_array_v<V>) {
				if(values.size() != mnd::meta::is_an_array<V>::size)
					fail("Wrong number of array elements in '" +
						entry + "'.");
			}

			if(!CLI::detail::lexical_conversion<V, V>(values, value))
				fail("Invalid map value in '" + entry + "'.");
		}

		if(!parsed.emplace(std::move(key), std::move(value)).second)
			fail("Duplicate map key '" + key_text + "'.");
	}
	return parsed;
}

} //namespace mnd::cli::detail

namespace mnd::type_traits {

template<typename T, typename S = std::istream>
using is_istreamable = CLI::detail::is_istreamable<T, S>;
template<typename T, typename S = std::ostream>
using is_ostreamable = CLI::detail::is_ostreamable<T, S>;

} // namespace mnd::type_traits

/* Overload for non-enum types. */
template <
	DisplayDefault d = DisplayDefault::Yes,
	typename T,
	typename std::enable_if<!std::is_enum_v<T>>::type* = nullptr
> CLI::Option* add_logged_option (
	CLI::App& app,
	const std::string& name,
	T& variable,
	const std::string& description
) {
	auto state = std::make_shared<mnd::cli::detail::State>();
	constexpr bool is_appendable = CLI::detail::is_mutable_container<T>::value;

	const std::string default_value = CLI::detail::to_string(variable);
	auto* opt = app.add_option_function<T>(
		name,
		[&variable, name, state](const T& match) {
			const bool authoritative = std::exchange(state->current_is_authoritative, false);
			if constexpr(is_appendable) {
				const bool append = std::exchange(state->current_is_append, false);
				if(append && !authoritative && !state->authoritative_seen) {
					std::copy(match.begin(), match.end(), std::inserter(variable, variable.end()));
					WARN("Appended to option {}: {}\n",
						styled(name, mnd::style::bold_yellow),
						styled(mnd::cli::detail::format_value(variable), mnd::style::bold_cyan));
					return;
				}
			}
			if(!authoritative && state->authoritative_seen)
				return;

			variable = match;
			state->authoritative_seen |= authoritative;
			WARN("Parsed {}option {} as {}\n",
				styled(authoritative ? "authoritative " : "", fmt::emphasis::bold),
				styled(name, mnd::style::bold_yellow),
				styled(mnd::cli::detail::format_value(variable), mnd::style::bold_cyan));
		}, description);

	if constexpr(is_appendable) {
		opt->transform(CLI::Validator{[state, opt](std::string& input) -> std::string {
			// A validator index can repeat for tuple-valued elements. Match the first
			// actual result of this occurrence, including when a delimiter splits it.
			const auto& results = opt->results();
			if(results.empty() || &input != &results.front())
				return {};
			state->current_is_authoritative = false;
			state->current_is_append = false;
			if(input.empty())
				return {};
			if(mnd::cli::detail::has_conflicting_prefixes(input))
				return "Cannot combine '+' and '!' prefixes.";

			state->current_is_authoritative = input.front() == mnd::cli::detail::auth_sym;
			state->current_is_append = input.front() == mnd::cli::detail::append_sym;
			if(state->current_is_append && input.size() == 1)
				return "Expected a value after '+'.";
			if(state->current_is_authoritative || state->current_is_append)
				input.erase(input.begin());
			return {};
		}, ""});
	} else {
		opt->transform([state](std::string input) {
			if(!input.empty() && input.front() == mnd::cli::detail::auth_sym) {
				state->current_is_authoritative = true;
				input.erase(input.begin());
			}

			/* Expand decimal suffixes. */
			if constexpr(std::is_integral_v<T>) {
				if(!input.empty()) {
					size_t zeros = 0;
					switch(input.back()) {
						case 'k': zeros = 3; break;
						case 'M': zeros = 6; break;
						case 'G': zeros = 9; break;
						default: break;
					}
					if(zeros != 0)
						input.replace(input.size() - 1, 1, zeros, '0');
				}
			}
			return input;
		});
	}
	opt->trigger_on_parse();

	if constexpr(d == DisplayDefault::Yes)	
		opt->default_str(default_value);
	return opt;
}

template <
	DisplayDefault d = DisplayDefault::Yes,
	typename E,
	typename std::enable_if<std::is_enum_v<E>>::type* = nullptr
> CLI::Option* add_logged_option (
	CLI::App& app,
	const std::string& name,
	E& variable,
	const std::string& description
) {
	auto state = std::make_shared<mnd::cli::detail::State>();
	const std::string default_value = std::string{magic_enum::enum_name(variable)};
	auto* opt = app.add_option_function<std::string>(
		name,
		[&variable, name, state](const std::string& s) {
			auto e = magic_enum::enum_cast<E>(s);
			if(!e)
				throw CLI::ValidationError(name, fmt::format("Validation error for enum: \'{}\', "
					"passed in \'{}\' which is not parsable.",
					mnd::type_name<E>(), s));
			if(state->current_is_authoritative) {
				// The ! occurrence overrides everything.
				variable = *e;
				state->authoritative_seen = true;
				WARN("Parsed {} option {} as {}\n",
					styled("authoritative", fmt::emphasis::bold),
					styled(name, mnd::style::bold_yellow),
					styled(mnd::cli::detail::format_value(s), mnd::style::bold_cyan));
			} else if(!state->authoritative_seen) {
				variable = *e;
				WARN("Parsed option {} as {}\n",
					styled(name, mnd::style::bold_yellow),
					styled(mnd::cli::detail::format_value(s), mnd::style::bold_cyan));
			}
			state->current_is_authoritative = false;
		},
		fmt::format("Enum: {}. {}", magic_enum::enum_names<E>(), description))
		->transform( [state](std::string input) -> std::string {
			if(!input.empty() && input.front() == mnd::cli::detail::auth_sym) {
				state->current_is_authoritative = true;
				input.erase(input.begin());
			}
			return input; // RVO
		})
		->trigger_on_parse();

	if constexpr(d == DisplayDefault::Yes)
		opt->default_str(default_value);

	return opt;
}

/* A more specialized overload to parse a sequence of enum tokens. */
template <
	DisplayDefault d = DisplayDefault::Yes,
	typename E,
	typename std::enable_if<std::is_enum_v<E>>::type* = nullptr
> CLI::Option* add_logged_option (
	CLI::App& app,
	const std::string& name,
	std::vector<E>& variable,
	const std::string& description
) {
	auto state = std::make_shared<mnd::cli::detail::State>();

	std::vector<std::string> default_values;
	default_values.reserve(variable.size());

	for(const auto e : variable)
		default_values.emplace_back(magic_enum::enum_name(e));

	/* First: parse the whole thing into a vector of strings.., and we go from there. */
	auto* opt = app.add_option_function<std::vector<std::string>>(
		name,
		[&variable, name, state](const std::vector<std::string>& matches) {
			std::vector<E> parsed;
			parsed.reserve(matches.size());

			for(const auto& s : matches) {
				auto e = magic_enum::enum_cast<E>(s);
				if(!e)
					throw CLI::ValidationError(name,
						fmt::format("Validation error for enum: \'{}\', "
						"passed in \'{}\' which is not parsable.",
						mnd::type_name<E>(), s));

				parsed.push_back(*e);
			}

			if(state->current_is_authoritative) {
				// The ! occurrence overrides everything.
				variable = std::move(parsed);
				state->authoritative_seen = true;

				WARN("Parsed {} option {} as {}\n",
					styled("authoritative", fmt::emphasis::bold),
					styled(name, mnd::style::bold_yellow),
					styled(mnd::cli::detail::format_value(matches), mnd::style::bold_cyan));
			} else if(!state->authoritative_seen) {
				variable = std::move(parsed);
				WARN("Parsed option {} as {}\n",
					styled(name, mnd::style::bold_yellow),
					styled(mnd::cli::detail::format_value(matches), mnd::style::bold_cyan));
			}
			state->current_is_authoritative = false;
		},
		fmt::format("Enum: {}. {}", magic_enum::enum_names<E>(), description))
		->transform([state](std::string input) -> std::string {
			if(!input.empty() &&
			input.front() == mnd::cli::detail::auth_sym)
			{
				state->current_is_authoritative = true;
				input.erase(input.begin());
			}

			return input;
		})
		->trigger_on_parse();

	if constexpr(d == DisplayDefault::Yes)
		opt->default_str(CLI::detail::to_string(default_values));

	return opt;
}

template <
	DisplayDefault d = DisplayDefault::Yes,
	typename... Ts
> CLI::Option* add_logged_option (
	CLI::App& app,
	const std::string& name,
	std::tuple<Ts...>& variable,
	const std::string& description
) {
	constexpr size_t N = sizeof...(Ts);
	static_assert(N > 0, "Add_logged_option for tuples needs at least one tuple element!");

	using Tuple = std::tuple<Ts...>;

	auto state = std::make_shared<mnd::cli::detail::State>();

	/* First: parse the whole thing into a vector of strings.., and we go from there. */
	auto* opt = app.add_option_function<std::vector<std::string>>(
		name,
		[&variable, name, state](const std::vector<std::string>& args) {
			const bool authoritative = state->current_is_authoritative;
			state->current_is_authoritative = false;

			/* Copy it, if fails then atleast it leaves the original unmutated. */
			auto parsed = variable;

			mnd::static_for<0, N>([&](auto I) {
				constexpr size_t i = decltype(I)::value;
				if(i >= args.size())
					return;

				if(!CLI::detail::lexical_cast(args[i], std::get<i>(parsed))) {
					throw CLI::ValidationError(name, fmt::format("Arg: {}, invalid tuple "
						"element at index {} cannot be parsed from '{}' into underlying type: {}\n",
						name, i, styled(args[i], fmt::emphasis::bold),
						mnd::type_name<std::tuple_element_t<i,Tuple>>())
					);
				}
			});

			if(state->authoritative_seen && !authoritative)
				return;

			variable = std::move(parsed);
			if(authoritative)
				state->authoritative_seen = true;

			std::ostringstream supplied, defaulted; std::string sep{};
			mnd::print_tuple(supplied, variable, 0, args.size());
			if(args.size() < N) {
				mnd::print_tuple(defaulted, variable, args.size());
				sep = ", ";
			}
			WARN("Parsed {}option {} as {}{}{}\n",
				styled(authoritative ? "authoritative " : "", fmt::emphasis::bold),
				styled(name, mnd::style::bold_yellow),
				styled(supplied.str(), mnd::style::bold_cyan), sep,
				styled(defaulted.str(), mnd::style::bold_magenta));
		},
		description
	)
	->type_size(1)
	->expected(1, static_cast<int>(N))
	->allow_extra_args(false)
	->transform([state](std::string input) -> std::string {
		if(!input.empty() &&
		input.front() == mnd::cli::detail::auth_sym)
		{
			state->current_is_authoritative = true;
			input.erase(input.begin());
		}
		return input;
	})
	->trigger_on_parse()
	->type_name(CLI::detail::type_name<Tuple>());

	if constexpr(d == DisplayDefault::Yes) {
		std::ostringstream ss;
		mnd::print_tuple(ss, variable);
		opt->default_str(ss.str());
	}

	return opt;
}

template<
	DisplayDefault d = DisplayDefault::Yes,
	typename K, typename V, typename Compare, typename Alloc
> CLI::Option* add_logged_option(
	CLI::App& app,
	const std::string& name,
	std::map<K, V, Compare, Alloc>& variable,
	const std::string& description,
	std::array<char, 2> seps = {':', ';'} // [0]: map sep; [1]: sequence sep
) {
	using Map = std::map<K, V, Compare, Alloc>;

	auto state = std::make_shared<mnd::cli::detail::State>();

	auto* opt = app.add_option_function<std::string>(
		name,
		[&variable, name, state, seps](std::string const& raw) {
			std::string input = raw;

			if(mnd::cli::detail::has_conflicting_prefixes(input))
				throw CLI::ValidationError(name, "Cannot combine '+' and '!' prefixes.");

			const bool authoritative = !input.empty()
				&& input.front() == mnd::cli::detail::auth_sym;
			const bool append = !input.empty()
				&& input.front() == mnd::cli::detail::append_sym;

			if(authoritative || append)
				input.erase(input.begin());

			auto parsed = mnd::cli::detail::parse_map(
				input, name, seps, Map(variable.key_comp(), variable.get_allocator()));

			if(state->authoritative_seen && !authoritative)
				return;

			if(append) {
				variable.merge(parsed);
				WARN("Appended to option {}: {}\n",
					styled(name, mnd::style::bold_yellow),
					styled(mnd::cli::detail::format_value(variable), mnd::style::bold_cyan));
				return;
			}

			variable = std::move(parsed);

			if(authoritative)
				state->authoritative_seen = true;

			WARN("Parsed {}option {} as {}\n",
				styled(authoritative ? "authoritative " : "", fmt::emphasis::bold),
				styled(name, mnd::style::bold_yellow),
				styled(mnd::cli::detail::format_value(variable), mnd::style::bold_cyan));
		},
		description
	)
	->type_size(1)
	->expected(1)
	->delimiter('\0')
	->trigger_on_parse()
	->type_name(
		std::string{CLI::detail::type_name<K>()} + seps[0] + CLI::detail::type_name<V>()
		+ '[' + seps[1] +
		CLI::detail::type_name<K>() + seps[0] + CLI::detail::type_name<V>()
		+ "...]"
	);

	if constexpr(d == DisplayDefault::Yes)
		opt->default_str(CLI::detail::to_string(variable));

	return opt;
}

/* For the Option<T> wrapper, also expose a CLI tool template specialization
 * to parse it properly, otherwise boilerplate reeks through the code. */
namespace mnd::cli::detail {

inline constexpr char empty_sym = '@';
inline constexpr char reset_sym = '~';

} // namespace mnd::cli::detail

template <
	DisplayDefault d = DisplayDefault::Yes,
	typename T
> CLI::Option* add_logged_option (
	CLI::App& app,
	const std::string& name,
	mnd::Option<T>& variable,
	const std::string& description
) {
	using mnd::literals::operator""_rgb;
	static_assert(
		std::is_default_constructible_v<T>,
		"mnd::Option<T> CLI parsing requires default-constructible type T."
	);
	/* God I love undocumented API. So basically the tokenising begins *before*
	 * transformers take place. E.g. `--flag=!@` cannot be parsed for Option<array> ...
	 * Just had to dissect the library like usual. HINT: people please write your docs. */
	
	/* Inside CLI11.hpp:
	 *   using results_t = std::vector<std::string>;
	 *   using callback_t = std::function<bool(const results_t &)>;
	 */

	auto state = std::make_shared<mnd::cli::detail::State>();
	
	CLI::callback_t callback =
	[&variable, name, state](const CLI::results_t& raw) -> bool {
		if(raw.empty())
			return false;

		/* Copy because we're going to strip the authoritative prefix
		 * from the first vector's element before delegating to CLI11. */
		auto input = raw;
		auto& first = input.front();
	
		/* Problem is that for containers, passing a single flag e.g. '~' will result
		 * in its results vector being padded by empty strings... */
		auto is_magic = [&input, &first](char symbol) {
			return first.size() == 1 &&
			first.front() == symbol &&
			std::all_of(
				std::next(input.begin()),
				input.end(),
				[](const std::string& s) { return s.empty(); }
			);
		};

		const bool authoritative =
			!first.empty() &&
			first.front() == mnd::cli::detail::auth_sym;

		if(authoritative)
			first.erase(first.begin());

		/* A lone '!' token isn't a valid value. */
		if(first.empty())
			return false;

		const bool reset = is_magic(mnd::cli::detail::reset_sym);
		const bool empty = is_magic(mnd::cli::detail::empty_sym);

		T match{}; // local placeholder for value

		/* '@' and '~' both yield T{},
		 * otherwise use CLI11's normal conversion for T. */
		if(!reset && !empty) {
			if(!CLI::detail::lexical_conversion<T,T>(input, match))
				return false;
			/* On successful conversion, keep going. */
		}

		/* '!x' parse always wins.
		 * Ordinary x is ignored after any !x
		 * a later !x can replace an earlier !x */
		if(!authoritative && state->authoritative_seen)
			return true;

		if(authoritative)
			state->authoritative_seen = true;

		variable = mnd::Some{std::move(match)};

		if(reset) {
			variable.reset();

			WARN("Parsed {}sum-type reset option {} as {}\n",
				styled(authoritative ? "authoritative " : "", fmt::emphasis::bold),
				styled(name, mnd::style::bold_yellow),
				styled("none", fg(0xCC6600_rgb)));

			return true;
		}

		WARN("Parsed {}sum-type option {} as {}{}\n",
			styled(authoritative ? "authoritative " : "", fmt::emphasis::bold),
			styled(name, mnd::style::bold_yellow),
			styled(empty ? "defaulted value: " : "", fg(0xFF66FF_rgb)),
			styled(mnd::cli::detail::format_value(variable.unwrap()), mnd::style::bold_cyan));

		return true;
	};
	
	auto* opt = app.add_option(
		name,
		std::move(callback),
		description
		 + fmt::format("\n{} flag requests an explicitly empty object (but in the value-given variant), \n{} requests a reset back to the no-value-given variant.",
			styled(fmt::format("\'{:c}\'", mnd::cli::detail::empty_sym), fg(0xFF66FF_rgb)),
			styled(fmt::format("\'{:c}\'", mnd::cli::detail::reset_sym), fg(0xCC6600_rgb)))
	)
	->type_name(CLI::detail::type_name<T>())
	->type_size(
		1, CLI::detail::type_count<T>::value
	)
	->expected(
		CLI::detail::expected_count<T>::value
	)
	->trigger_on_parse();

	if constexpr(d == DisplayDefault::Yes) {
		opt->default_str(
			variable.map([](const auto& value) {
				return CLI::detail::to_string(value);
			}).value_or("none")
		);
	}

	return opt;
}

/* Append parsed values from each occurrence; no overriding or auth flags.
 * Can't pass in tuples, option etc. Has to be a type natively understood by the CLI11. */
template<typename T>
CLI::Option* add_logged_option_seq (
	CLI::App& app,
	const std::string& name,
	std::vector<T>& variable,
	const std::string& description
) {
	auto* opt = app.add_option_function<std::vector<T>>(
		name,
		[&variable, name](const std::vector<T>& matches) {
			for(const auto& match : matches) {
				variable.push_back(match);
				WARN("Appended option {} as {}\n",
					styled(name, mnd::style::bold_yellow),
					styled(mnd::cli::detail::format_value(match), mnd::style::bold_cyan));
			}
		},
		description
	)->trigger_on_parse();

	return opt;
}

/* Each occurrence supplies one complete map in argument order. */
template<typename K, typename V, typename Compare, typename Alloc>
CLI::Option* add_logged_option_seq(
	CLI::App& app,
	const std::string& name,
	std::vector<std::map<K, V, Compare, Alloc>>& variable,
	const std::string& description,
	std::array<char, 2> seps = {':', ';'}
) {
	using Map = std::map<K, V, Compare, Alloc>;

	return app.add_option_function<std::string>(
		name,
		[&variable, name, seps](const std::string& input) {
			auto& parsed = variable.emplace_back(mnd::cli::detail::parse_map(input, name, seps, Map{}));
			WARN("Appended option {} as {}\n",
				styled(name, mnd::style::bold_yellow),
				styled(mnd::cli::detail::format_value(parsed), mnd::style::bold_cyan));
		},
		description
	)
	->type_size(1)
	->expected(1)
	->delimiter('\0')
	->trigger_on_parse();
}

template<typename T>
CLI::Option* add_logged_flag (
	CLI::App& app,
	std::string name,
	T& variable,
	std::string description
) {
	static_assert(std::is_same_v<T, bool> || std::is_same_v<T, int>,
		"Supplied type the add_logged_flag must be either bool or int.");

	return app.add_flag(name, variable, description)
		->each(
			[name](const std::string& match) {
				WARN("Parsed flag {} as {}\n",
					styled(name, mnd::style::bold_yellow),
					styled(match, mnd::style::bold_cyan));
			}
		);
}

namespace mnd {

class Argv {
	std::vector<std::string> storage;
	std::vector<char*> argv;
	const size_t capacity;

public:
	Argv() = delete;
	Argv(size_t n) : capacity(n) {
		assert(n > 0 && "Cannot construct argv without at least one entry (program name).");
		storage.reserve(n);
		argv.reserve(n+1); // fills with nullptr
		argv.push_back( nullptr );
	}
	int argc() const noexcept {
		return static_cast<int>(argv.size()) - 1;
	}

	char** data() noexcept {
		return argv.data();
	}
	
	int push_back(std::string );
	const char* operator[](size_t i) const noexcept { return argv[i]; }
};

/* Parse a block of text (1st arg) and the program name (2nd argument) into an
 * argv/argc format, which can then be delegated to exec(3) family: execvp */
Argv parse_argv(std::string_view, std::string );

#ifdef __linux__
/* Get the executable path which invokes this call. For ROOT macros, use
 * `gInterpreter` API instead. */
namespace fs {
std::filesystem::path current_executable_path();
std::filesystem::path current_executable_name();
}
#endif // __linux__

/* Parse an array range from a text input by a separator 'c' */
template<unsigned char c, typename Cont,
	typename std::enable_if<mnd::meta::is_an_array_v<Cont>>::type* = nullptr
> std::istream& operator>>(std::istream& in, Cont& out) {
	constexpr size_t N = mnd::meta::is_an_array<Cont>::size;

	for(size_t i=0; i<N; ++i) {
		if(i != 0) {
			char sep{};
			if(!(in >> sep) || sep != c) {
				in.setstate(std::ios::failbit);
				return in;
			}
		}
		if(!(in >> out[i])) {
			return in;
		}
	}
	return in;
}

/* Other overload is specifically for dynamically sized objects */
template<unsigned char c, typename T>
std::istream& operator>>(std::istream& in, std::vector<T>& out) {
	T value;
	
	/* Try fetching an entry. Can immediately fail and be empty.
	 * In this case, just promptly return. */
	if(!(in >> value))
		return in;
	
	out.push_back(value);

	while(true) {
		const auto next = in.peek();

		if(next == std::char_traits<char>::eof() ||
		   next != c)
		{
			return in;
		}
		in.get(); // consume it

		if(!(in >> value)) {
			in.setstate(std::ios::failbit); // if the separator is consumed, next token must be a valid value.
			return in;
		}
		out.push_back(std::move(value));
	}
	return in;
}

constexpr std::string_view smiley_cat = "／(人⌒ ‿‿ ⌒ 人)＼";

} // namespace mnd

namespace CLI {

/* Extra validator wrapper */
template<typename T>
Validator RangeOrEmpty(T min, T max) {
	return Validator {
		[range = Range(min, max)](std::string& input) mutable -> std::string {
			return input == "{}" ? std::string{} : range(input);
		},
		std::string(detail::type_name<T>()) +
			" in [" + std::to_string(min) +
			" - " + std::to_string(max) +
			"] or none"
		,
		"RangeOrEmpty"
	};
}

} // namespace CLI

template<>
struct fmt::formatter<mnd::Argv> {
	constexpr auto parse(fmt::format_parse_context& ctx) { return ctx.begin(); }

	template<typename Context>
	auto format(const mnd::Argv& argv, Context& ctx) const {
		auto out = ctx.out();
		for(int i = 0; i < argv.argc(); ++i)
			out = fmt::format_to(out, "{} ", argv[i]);
		return out;
	}
};
