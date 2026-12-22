# Source and replay custody

The copy in this folder is byte-identical to the indicated research source. The public research checkout base is `9ade2801a7d0b5ebe16a9fc01923b93926246833`. Some current experiments live in the local working tree. The digests below bind the actual contents. The standalone replay exercises the comparison described in the row README.

| Local copy | Working source | SHA-256 |
| --- | --- | --- |
| [wall_counts.json](wall_counts.json) | [Research original](../../reverse-engineering-reality/openwave/interval_echo/row_08/receipt.json) | `52fbf90e501561865b0d397c18c0f9465ff3764c3d1fbbed5511d6f6d52a1aba` |

Check the entire local packet with `LC_ALL=C shasum -a 256 -c SHA256SUMS` from this directory.
