#pragma once

#include "aims/types.hpp"

namespace aims::index {

struct Posting {
  DocumentId document_id{0};
  SequenceId sequence_id{0};
  Position position{0};
  Strand strand{Strand::Forward};

  friend auto operator<=>(const Posting&, const Posting&) = default;
};

} // namespace aims::index
