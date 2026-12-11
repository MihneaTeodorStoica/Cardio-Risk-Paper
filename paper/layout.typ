// SPDX-License-Identifier: MIT

// Keep long tables pageable and keep captions with their associated content.
#set table(inset: (x: 1.4mm, y: 1mm))
#show figure.where(kind: table): set block(breakable: true)
#show figure.caption: caption => block(sticky: true, breakable: false, caption)
