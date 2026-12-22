"""Log in to EarthScope with the SDK device-code flow and store refreshable tokens.

Run from the repository root and follow the printed URL and code in a browser::

    pixi run python scripts/earthscope_login.py

Tokens (access and refresh) are written to ``<output-dir>/sso_tokens.json``
(default ``~/.earthscope``), which ``gnss.archives.earthscope_token`` reads and
refreshes automatically, so later downloads need no manual token copying. Uses
``earthscope_sdk`` (installed with gnssrefl); tokens are never printed.
"""

import argparse
from pathlib import Path
import sys

from earthscope_sdk.auth.device_code_flow import DeviceCodeFlowSimple

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gnss.archives import EARTHSCOPE_SDK_TOKENS, token_expiry  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=Path, default=EARTHSCOPE_SDK_TOKENS.expanduser().parent)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    flow = DeviceCodeFlowSimple(args.output_dir / EARTHSCOPE_SDK_TOKENS.name)
    flow.do_flow()
    (args.output_dir / EARTHSCOPE_SDK_TOKENS.name).chmod(0o600)
    print(f"Saved EarthScope tokens to {args.output_dir / EARTHSCOPE_SDK_TOKENS.name}; "
          f"access token expires {token_expiry(flow.access_token):%Y-%m-%d %H:%M} UTC "
          f"(refreshed automatically: {flow.has_refresh_token})", flush=True)


if __name__ == "__main__":
    main()
