"""Options shared by the test suites of all packages.

This file sits at the repository root so that pytest registers the options whichever test paths it
is given.
"""

import pytest

VST_LIVE = "--vst-live"


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        VST_LIVE,
        action="store_true",
        default=False,
        help="Also run the tests marked vst_live, which call the RKI VST test server. That server answers only "
        "whitelisted IP addresses; see packages/grzctl/docs/test-fixtures.md.",
    )


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line(
        "markers", f"vst_live: calls the RKI VST test server; runs only with {VST_LIVE} from a whitelisted host"
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    if config.getoption(VST_LIVE):
        return
    skip = pytest.mark.skip(reason=f"calls the RKI VST test server; pass {VST_LIVE} from a whitelisted host")
    for item in items:
        if "vst_live" in item.keywords:
            item.add_marker(skip)
