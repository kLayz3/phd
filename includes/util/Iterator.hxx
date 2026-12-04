#pragma once

#include "util/Option.hxx"

namespace mnd {
template<typename It>
struct Cursor {
    It current;
    It end;

    [[nodiscard]] mnd::Option<It> next() noexcept {
        if(current == end)
            return mnd::None;

        return mnd::Some{current++};
    }

	bool ended() const noexcept {
		return current == end;
	}
};

template<typename C>
auto iter(C& c) {
    return Cursor<decltype(c.begin())>{ c.begin(), c.end() };
}
template<typename C>
auto iter(const C& c) {
    return Cursor<decltype(c.begin())>{ c.begin(), c.end() };
}

} // namespace mnd
