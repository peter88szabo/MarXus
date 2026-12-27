# Potential energy diagram test data

These four MESS network records exercise the Workbench layout tests.
They contain stationary-point energies and connectivity. The full
kinetic inputs require external Rotd files, variational paths or other
models. The records stay outside the Workbench catalog and installer.

| Network | Wells | Fragment channels | Connections | Fixed E + ZPE levels |
| --- | ---: | ---: | ---: | ---: |
| [Vinyl + O₂](c2h3o2.json) | 8 | 9 | 19 | 33 |
| [C₃H₃ isomers](c3h3.json) | 6 | 4 | 16 | 20 |
| [Nitromethane](ch3no2.json) | 4 | 5 | 10 | 14 |
| [Ethyl + O₂](c2h5o2.json) | 2 | 5 | 7 | 10 |

The JSON files include checksums of the original inputs. The PNG files
preserve earlier layout examples. In tests, the native renderer checks
the number of levels and connections and the placement of labels.

To check the extraction against a local MESS example collection, set
`FIXTURES` to this directory and `MESS_EXAMPLES` to the directory
containing the four original example subdirectories. Run the following
in a calculation directory.

```sh
python3 "$FIXTURES/extract.py" "$MESS_EXAMPLES" --out "$FIXTURES" --check
```
