! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Brotli (RFC 7932) decompression for the BROTLI-compressed pages (parquet codec 4) of
! DataFrame.to_parquet(compression='brotli'), read by qis/file_utils.py load_df_from_parquet,
! without external libraries. The complete format is decoded: the window size, any number of
! meta-blocks (compressed, uncompressed and metadata / empty ones), simple and complex prefix
! codes, block switching for literals, insert-and-copy commands and distances (block types and
! counts), the context modes LSB6 / MSB6 / UTF8 / signed with run-length and move-to-front coded
! context maps, the insert-and-copy and distance alphabets (postfix bits, direct codes, the ring
! buffer of the last four distances) and references to the static dictionary with its 121 word
! transforms. The whole output is kept, so every backward distance within the window can be
! resolved; overruns of the input, invalid codes and length mismatches make ok = .false.
!
! Static dictionary: the 122,784-byte dictionary of RFC 7932 Appendix A (google/brotli
! c/common/dictionary.bin, Copyright 2013 Google Inc., MIT License; SHA-256 20e42eb1b511c218
! 06d4d227d07e5dd06877d8ce7b3a817f378f313653f35c70) is read at its first use from the file named
! by set_brotli_dictionary_path, else by the environment variable QIS_BROTLI_DICT, else
! data/brotli_dictionary.bin relative to the working directory (the project root). Streams that
! make no dictionary reference never read it. The context lookup table and the transform
! prefixes, suffixes and types below are those of google/brotli c/common/context.c and
! transform.c (Copyright 2013 Google Inc., MIT License), which equal the tables of RFC 7932
! sections 7.1 and Appendix B.
module qis_brotli
use qis_bytes, only: int8, int64, byte_buffer, bb_reserve, read_file_bytes, to_byte
implicit none
private
public :: brotli_decompress, set_brotli_dictionary_path, brotli_dictionary_path, brotli_dictionary_stats, &
   BROTLI_DICT_SIZE

integer, parameter :: BROTLI_DICT_SIZE = 122784
character(len=*), parameter :: DEFAULT_DICT = 'data/brotli_dictionary.bin'

type :: huff_t
   ! canonical prefix code: single >= 0 for a one-symbol (zero-bit) code; cnt(l) codes of length
   ! l, sym the symbols in canonical order and root(0:255) = symbol * 16 + length of the codes
   ! up to 8 bits indexed by the next 8 input bits (-1: a longer code)
   integer :: single = -1
   integer :: cnt(0:15) = 0
   integer, allocatable :: sym(:), root(:)
end type huff_t

type :: bitreader
   ! LSB-first bit reader: buf holds cnt bits, p is the next input byte; over counts the zero
   ! bytes fed past the end of the input
   integer(int64) :: buf = 0
   integer :: cnt = 0, p = 0, n = 0, over = 0
end type bitreader

! insert / copy length codes (RFC 7932 section 5), cells of the insert-and-copy alphabet
integer, parameter :: INS_BASE(0:23) = [0, 1, 2, 3, 4, 5, 6, 8, 10, 14, 18, 26, 34, 50, 66, 98, 130, &
   194, 322, 578, 1090, 2114, 6210, 22594]
integer, parameter :: INS_EXTRA(0:23) = [0, 0, 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 7, 8, 9, &
   10, 12, 14, 24]
integer, parameter :: CPY_BASE(0:23) = [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 18, 22, 30, 38, 54, 70, &
   102, 134, 198, 326, 582, 1094, 2118]
integer, parameter :: CPY_EXTRA(0:23) = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 7, &
   8, 9, 10, 24]
integer, parameter :: CELL_INS(0:10) = [0, 0, 0, 0, 8, 8, 0, 16, 8, 16, 16]
integer, parameter :: CELL_CPY(0:10) = [0, 8, 0, 8, 0, 8, 16, 0, 16, 8, 16]
! block count codes (section 6)
integer, parameter :: BL_BASE(0:25) = [1, 5, 9, 13, 17, 25, 33, 41, 49, 65, 81, 97, 113, 145, 177, &
   209, 241, 305, 369, 497, 753, 1265, 2289, 4337, 8433, 16625]
integer, parameter :: BL_EXTRA(0:25) = [2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 7, 8, &
   9, 10, 11, 12, 13, 24]
! code length code order and the static code of the code length code lengths (section 3.5)
integer, parameter :: CL_ORDER(0:17) = [1, 2, 3, 4, 0, 5, 17, 6, 16, 7, 8, 9, 10, 11, 12, 13, 14, 15]
integer, parameter :: CLC_LEN(0:15) = [2, 2, 2, 3, 2, 2, 2, 4, 2, 2, 2, 3, 2, 2, 2, 4]
integer, parameter :: CLC_VAL(0:15) = [0, 4, 3, 2, 0, 4, 3, 1, 0, 4, 3, 2, 0, 4, 3, 5]
! distance short codes 0 .. 15: which of the last distances, and the delta (section 4)
integer, parameter :: DSHORT_IDX(0:15) = [1, 2, 3, 4, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2]
integer, parameter :: DSHORT_DELTA(0:15) = [0, 0, 0, 0, -1, 1, -2, 2, -3, 3, -1, 1, -2, 2, -3, 3]
! static dictionary word counts (log2) by word length (Appendix A)
integer, parameter :: NDBITS(0:24) = [0, 0, 0, 0, 10, 10, 11, 11, 10, 10, 10, 10, 10, 9, 9, 8, 7, 7, &
   8, 7, 7, 6, 6, 5, 5]
! context lookup (section 7.1): context = LUT(512 * mode + p1) | LUT(512 * mode + 256 + p2)
! transforms (Appendix B): prefix id, type, suffix id; the 50 affix strings AFFIX_BYTES(
! AFFIX_OFFSET(k) : AFFIX_OFFSET(k + 1) - 1); types 0 identity, 1-9 omit last 1-9,
! 10 uppercase first, 11 uppercase all, 12-20 omit first 1-9
integer, parameter :: CONTEXT_LUT(0:2047) = [ &
   0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, &
   32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, &
   0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, &
   32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, &
   0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, &
   32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, &
   0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, &
   32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 7, &
   8, 8, 8, 8, 9, 9, 9, 9, 10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, &
   16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18, 19, 19, 19, 19, 20, 20, 20, 20, 21, 21, 21, 21, 22, 22, 22, 22, 23, 23, 23, 23, &
   24, 24, 24, 24, 25, 25, 25, 25, 26, 26, 26, 26, 27, 27, 27, 27, 28, 28, 28, 28, 29, 29, 29, 29, 30, 30, 30, 30, 31, 31, 31, 31, &
   32, 32, 32, 32, 33, 33, 33, 33, 34, 34, 34, 34, 35, 35, 35, 35, 36, 36, 36, 36, 37, 37, 37, 37, 38, 38, 38, 38, 39, 39, 39, 39, &
   40, 40, 40, 40, 41, 41, 41, 41, 42, 42, 42, 42, 43, 43, 43, 43, 44, 44, 44, 44, 45, 45, 45, 45, 46, 46, 46, 46, 47, 47, 47, 47, &
   48, 48, 48, 48, 49, 49, 49, 49, 50, 50, 50, 50, 51, 51, 51, 51, 52, 52, 52, 52, 53, 53, 53, 53, 54, 54, 54, 54, 55, 55, 55, 55, &
   56, 56, 56, 56, 57, 57, 57, 57, 58, 58, 58, 58, 59, 59, 59, 59, 60, 60, 60, 60, 61, 61, 61, 61, 62, 62, 62, 62, 63, 63, 63, 63, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   8, 12, 16, 12, 12, 20, 12, 16, 24, 28, 12, 12, 32, 12, 36, 12, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 32, 32, 24, 40, 28, 12, &
   12, 48, 52, 52, 52, 48, 52, 52, 52, 48, 52, 52, 52, 52, 52, 48, 52, 52, 52, 52, 52, 48, 52, 52, 52, 52, 52, 24, 12, 28, 12, 12, &
   12, 56, 60, 60, 60, 56, 60, 60, 60, 56, 60, 60, 60, 60, 60, 56, 60, 60, 60, 60, 60, 56, 60, 60, 60, 60, 60, 24, 12, 28, 12, 0, &
   0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, &
   0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, &
   2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, &
   2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, &
   1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, &
   1, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 1, 1, 1, 1, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, &
   0, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, &
   16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, &
   24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, &
   24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, &
   32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, &
   32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32, &
   40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, &
   40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 48, 48, 48, 48, 48, 48, 48, 48, 48, 48, 48, 48, 48, 48, 48, 56, &
   0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, &
   2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, &
   3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, &
   3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, &
   4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, &
   4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, &
   5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, &
   5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7]
integer, parameter :: AFFIX_BYTES(0:166) = [ &
   32, 44, 32, 32, 111, 102, 32, 116, 104, 101, 32, 32, 111, 102, 32, 115, 32, 46, 32, 97, 110, 100, 32, 32, 105, 110, 32, 34, 32, 116, &
   111, 32, 34, 62, 10, 46, 32, 93, 32, 102, 111, 114, 32, 32, 97, 32, 32, 116, 104, 97, 116, 32, 39, 32, 119, 105, 116, 104, 32, 32, &
   102, 114, 111, 109, 32, 32, 98, 121, 32, 40, 46, 32, 84, 104, 101, 32, 32, 111, 110, 32, 32, 97, 115, 32, 32, 105, 115, 32, 105, 110, &
   103, 32, 10, 9, 58, 101, 100, 32, 61, 34, 32, 97, 116, 32, 108, 121, 32, 44, 61, 39, 46, 99, 111, 109, 47, 46, 32, 84, 104, 105, &
   115, 32, 32, 110, 111, 116, 32, 101, 114, 32, 97, 108, 32, 102, 117, 108, 32, 105, 118, 101, 32, 108, 101, 115, 115, 32, 101, 115, 116, 32, &
   105, 122, 101, 32, 194, 160, 111, 117, 115, 32, 32, 116, 104, 101, 32, 101, 32]
integer, parameter :: AFFIX_OFFSET(0:50) = [ &
   0, 1, 3, 11, 15, 17, 18, 23, 27, 28, 32, 34, 35, 37, 38, 43, 46, 52, 53, 59, 65, 69, 70, 76, 80, 84, &
   88, 92, 94, 95, 98, 100, 104, 107, 108, 110, 115, 122, 127, 130, 133, 137, 141, 146, 150, 154, 156, 160, 165, 167, 167]
integer, parameter :: TRANSFORM_PREFIX(0:120) = [ &
   49, 49, 0, 49, 49, 49, 0, 4, 49, 49, 49, 49, 49, 1, 49, 0, 49, 49, 48, 49, 49, 49, 49, 49, 49, 49, 49, 49, 49, 49, &
   0, 49, 5, 0, 49, 49, 49, 49, 49, 49, 49, 47, 49, 49, 49, 49, 49, 49, 49, 49, 49, 49, 0, 49, 49, 49, 49, 49, 49, 49, &
   49, 49, 47, 49, 49, 0, 49, 5, 49, 49, 49, 0, 35, 47, 49, 49, 49, 5, 49, 49, 49, 0, 49, 0, 49, 0, 49, 49, 49, 0, &
   49, 0, 49, 49, 49, 49, 0, 49, 0, 49, 49, 49, 45, 0, 49, 49, 49, 49, 49, 0, 0, 0, 49, 49, 49, 0, 49, 0, 0, 0, &
   0]
integer, parameter :: TRANSFORM_TYPE(0:120) = [ &
   0, 0, 0, 12, 10, 0, 0, 0, 0, 10, 0, 13, 1, 0, 0, 10, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 14, 2, 0, 0, &
   10, 0, 0, 0, 15, 0, 0, 0, 0, 16, 17, 0, 4, 0, 11, 0, 0, 0, 7, 1, 0, 0, 0, 0, 20, 18, 6, 0, 10, 8, &
   0, 0, 0, 5, 9, 10, 10, 0, 11, 10, 0, 0, 0, 0, 10, 0, 0, 0, 10, 10, 0, 0, 0, 11, 0, 11, 0, 11, 10, 0, &
   0, 10, 0, 0, 11, 0, 10, 11, 0, 10, 0, 11, 0, 0, 10, 11, 0, 11, 10, 10, 11, 11, 11, 11, 11, 11, 11, 11, 10, 11, &
   10]
integer, parameter :: TRANSFORM_SUFFIX(0:120) = [ &
   49, 0, 0, 49, 0, 47, 49, 0, 3, 49, 6, 49, 49, 0, 1, 0, 7, 9, 0, 8, 5, 10, 11, 49, 13, 14, 49, 49, 15, 16, &
   49, 12, 49, 1, 49, 18, 17, 19, 20, 49, 49, 49, 49, 22, 49, 23, 24, 25, 49, 26, 27, 28, 12, 29, 49, 49, 49, 21, 1, 49, &
   31, 32, 3, 49, 49, 1, 8, 21, 0, 10, 30, 5, 49, 2, 17, 36, 33, 0, 21, 5, 37, 30, 38, 0, 39, 49, 34, 8, 12, 21, &
   40, 12, 41, 42, 17, 43, 5, 10, 34, 33, 44, 5, 49, 33, 30, 30, 46, 1, 34, 33, 30, 1, 33, 21, 12, 5, 34, 12, 30, 34, &
   34]

character(len=:), allocatable, save :: dict_path_set
integer(int8), allocatable, save :: dict(:)
integer, save :: doffset(0:25) = 0
! diagnostics: static dictionary references decoded and the transforms they used
integer, save :: dict_refs = 0
logical, save :: transform_used(0:120) = .false.

contains

! ================================================================ dictionary

subroutine set_brotli_dictionary_path(path)
! the static dictionary file to use (overrides QIS_BROTLI_DICT and the default); a dictionary
! already loaded is dropped
character(len=*), intent(in) :: path
dict_path_set = trim(path)
if (allocated(dict)) deallocate (dict)
end subroutine set_brotli_dictionary_path

function brotli_dictionary_path() result(path)
! the static dictionary file: set_brotli_dictionary_path, QIS_BROTLI_DICT or the default
character(len=:), allocatable :: path
character(len=4096) :: v
integer :: ln, st
if (allocated(dict_path_set)) then
   path = dict_path_set
   return
end if
call get_environment_variable('QIS_BROTLI_DICT', v, ln, st)
if (st == 0 .and. ln > 0) then
   path = trim(v)
else
   path = DEFAULT_DICT
end if
end function brotli_dictionary_path

subroutine ensure_dictionary(ok, msg)
logical, intent(out) :: ok
character(len=:), allocatable, intent(inout) :: msg
character(len=:), allocatable :: path
integer :: l
ok = .true.
if (allocated(dict)) return
path = brotli_dictionary_path()
call read_file_bytes(path, dict, ok)
if (ok) ok = size(dict) == BROTLI_DICT_SIZE
if (.not. ok) then
   if (allocated(dict)) deallocate (dict)
   msg = 'brotli: the static dictionary '//path//' (122784 bytes) cannot be read; set QIS_BROTLI_DICT '// &
      'to the path of brotli_dictionary.bin'
   return
end if
doffset = 0
do l = 4, 24
   doffset(l + 1) = doffset(l) + l*shiftl(1, NDBITS(l))
end do
end subroutine ensure_dictionary

subroutine brotli_dictionary_stats(nrefs, ntransforms, reset)
! number of static dictionary references decoded so far and of distinct transforms among them
! (diagnostics for tests); reset = .true. clears the counts after reading them
integer, intent(out) :: nrefs, ntransforms
logical, intent(in), optional :: reset
nrefs = dict_refs
ntransforms = count(transform_used)
if (present(reset)) then
   if (reset) then
      dict_refs = 0
      transform_used = .false.
   end if
end if
end subroutine brotli_dictionary_stats

! ================================================================ bit reader

subroutine refill(inp, br)
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
do while (br%cnt <= 56)
   if (br%p < br%n) then
      br%buf = ior(br%buf, shiftl(int(iand(int(inp(br%p)), 255), int64), br%cnt))
      br%p = br%p + 1
   else
      br%over = br%over + 1
   end if
   br%cnt = br%cnt + 8
end do
end subroutine refill

integer function getbits(inp, br, n) result(v)
! the next n <= 32 bits (first bit read = least significant)
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
integer, intent(in) :: n
if (n == 0) then
   v = 0
   return
end if
if (br%cnt < n) call refill(inp, br)
v = int(iand(br%buf, shiftl(1_int64, n) - 1_int64))
br%buf = shiftr(br%buf, n)
br%cnt = br%cnt - n
end function getbits

subroutine align_byte(inp, br, ok)
! skip to the next byte boundary; the padding bits must be zero
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
logical, intent(inout) :: ok
integer :: k
k = mod(br%cnt, 8)
if (k > 0) then
   if (getbits(inp, br, k) /= 0) ok = .false.
end if
end subroutine align_byte

! ================================================================ prefix codes

integer function read_sym(inp, br, t) result(s)
! one symbol of the prefix code t (-1 for an invalid code)
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
type(huff_t), intent(in) :: t
integer :: v, e, code, first, idx, l, c
if (t%single >= 0) then
   s = t%single
   return
end if
if (br%cnt < 15) call refill(inp, br)
v = int(iand(br%buf, 32767_int64))
e = t%root(iand(v, 255))
if (e >= 0) then
   l = iand(e, 15)
   br%buf = shiftr(br%buf, l)
   br%cnt = br%cnt - l
   s = shiftr(e, 4)
   return
end if
code = 0; first = 0; idx = 0
do l = 1, 15
   code = ior(code, iand(shiftr(v, l - 1), 1))
   c = t%cnt(l)
   if (code - c < first) then
      br%buf = shiftr(br%buf, l)
      br%cnt = br%cnt - l
      s = t%sym(idx + code - first + 1)
      return
   end if
   idx = idx + c
   first = shiftl(first + c, 1)
   code = shiftl(code, 1)
end do
s = -1
end function read_sym

subroutine build_tree(lens, t, ok)
! canonical prefix code of the code lengths lens(0 : alphabet - 1) (section 3.2); one used
! symbol gives a zero-bit code
integer, intent(in) :: lens(0:)
type(huff_t), intent(out) :: t
logical, intent(out) :: ok
integer :: s, l, nz, offs(0:16), nextc(0:16), code, c, r, k, i
ok = .true.
t%cnt = 0
nz = 0
do s = 0, size(lens) - 1
   if (lens(s) > 0) then
      if (lens(s) > 15) then
         ok = .false.
         return
      end if
      t%cnt(lens(s)) = t%cnt(lens(s)) + 1
      nz = nz + 1
   end if
end do
if (nz == 0) then
   ok = .false.
   return
end if
if (nz == 1) then
   do s = 0, size(lens) - 1
      if (lens(s) > 0) t%single = s
   end do
   return
end if
allocate (t%sym(nz), t%root(0:255))
offs(1) = 0
do l = 1, 15
   offs(l + 1) = offs(l) + t%cnt(l)
end do
do s = 0, size(lens) - 1
   l = lens(s)
   if (l > 0) then
      offs(l) = offs(l) + 1
      t%sym(offs(l)) = s
   end if
end do
t%root = -1
code = 0
nextc(0) = 0
do l = 1, 15
   code = shiftl(code + t%cnt(l - 1), 1)
   nextc(l) = code
end do
do s = 0, size(lens) - 1
   l = lens(s)
   if (l == 0 .or. l > 8) cycle
   c = nextc(l)
   nextc(l) = nextc(l) + 1
   r = 0
   do i = 0, l - 1
      if (btest(c, i)) r = ibset(r, l - 1 - i)
   end do
   do k = r, 255, shiftl(1, l)
      t%root(k) = s*16 + l
   end do
end do
end subroutine build_tree

subroutine read_prefix_code(inp, br, alph, t, ok)
! a simple (HSKIP = 1) or complex prefix code over the alphabet 0 .. alph - 1 (sections 3.4, 3.5)
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
integer, intent(in) :: alph
type(huff_t), intent(out) :: t
logical, intent(out) :: ok
integer :: hskip, nsym, abits, syms(4), i, j, v, cl, num, space, s, prev, rep, repl, oldrep, delta, &
   ebits, newl, sym
integer :: clens(0:17)
integer, allocatable :: lens(:)
type(huff_t) :: clt
ok = .true.
allocate (lens(0:alph - 1))
lens = 0
hskip = getbits(inp, br, 2)
if (hskip == 1) then
   nsym = getbits(inp, br, 2) + 1
   abits = 0
   do while (shiftl(1, abits) < alph)
      abits = abits + 1
   end do
   do i = 1, nsym
      syms(i) = getbits(inp, br, abits)
      if (syms(i) >= alph) ok = .false.
      do j = 1, i - 1
         if (syms(j) == syms(i)) ok = .false.
      end do
   end do
   if (.not. ok) return
   select case (nsym)
   case (1)
      t%single = syms(1)
      return
   case (2)
      lens(syms(1)) = 1; lens(syms(2)) = 1
   case (3)
      lens(syms(1)) = 1; lens(syms(2)) = 2; lens(syms(3)) = 2
   case default
      if (getbits(inp, br, 1) == 0) then
         lens(syms(1:4)) = 2
      else
         lens(syms(1)) = 1; lens(syms(2)) = 2; lens(syms(3)) = 3; lens(syms(4)) = 3
      end if
   end select
   call build_tree(lens, t, ok)
   return
end if
! complex: code lengths of the code length alphabet, then the symbol code lengths
clens = 0
space = 32
num = 0
do i = hskip, 17
   if (br%cnt < 4) call refill(inp, br)
   v = int(iand(br%buf, 15_int64))
   br%buf = shiftr(br%buf, CLC_LEN(v))
   br%cnt = br%cnt - CLC_LEN(v)
   cl = CLC_VAL(v)
   clens(CL_ORDER(i)) = cl
   if (cl /= 0) then
      space = space - shiftr(32, cl)
      num = num + 1
      if (space <= 0) exit
   end if
end do
if (.not. (num == 1 .or. space == 0)) then
   ok = .false.
   return
end if
call build_tree(clens, clt, ok)
if (.not. ok) return
s = 0; prev = 8; rep = 0; repl = 0; space = 32768
do while (s < alph .and. space > 0)
   sym = read_sym(inp, br, clt)
   if (sym < 0) then
      ok = .false.
      return
   end if
   if (sym < 16) then
      rep = 0
      lens(s) = sym
      s = s + 1
      if (sym /= 0) then
         prev = sym
         space = space - shiftr(32768, sym)
      end if
   else
      ebits = merge(2, 3, sym == 16)
      newl = merge(prev, 0, sym == 16)
      if (repl /= newl) then
         rep = 0
         repl = newl
      end if
      oldrep = rep
      if (rep > 0) rep = shiftl(rep - 2, ebits)
      rep = rep + getbits(inp, br, ebits) + 3
      delta = rep - oldrep
      if (s + delta > alph) then
         ok = .false.
         return
      end if
      lens(s:s + delta - 1) = repl
      s = s + delta
      if (repl /= 0) space = space - shiftl(delta, 15 - repl)
   end if
   if (br%over > 8) then
      ok = .false.
      return
   end if
end do
if (space /= 0) then
   ok = .false.
   return
end if
call build_tree(lens, t, ok)
end subroutine read_prefix_code

integer function read_varnum(inp, br) result(v)
! NBLTYPES / NTREES: 1 .. 256 (section 9.2)
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
integer :: n
if (getbits(inp, br, 1) == 0) then
   v = 1
   return
end if
n = getbits(inp, br, 3)
if (n == 0) then
   v = 2
else
   v = shiftl(1, n) + getbits(inp, br, n) + 1
end if
end function read_varnum

integer function read_block_count(inp, br, t) result(v)
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
type(huff_t), intent(in) :: t
integer :: s
s = read_sym(inp, br, t)
if (s < 0 .or. s > 25) then
   v = -1
   return
end if
v = BL_BASE(s) + getbits(inp, br, BL_EXTRA(s))
end function read_block_count

subroutine read_context_map(inp, br, ntrees, cmap, ok)
! context map of section 7.3: run-length codes of zeros, optional inverse move-to-front
integer(int8), intent(in) :: inp(0:)
type(bitreader), intent(inout) :: br
integer, intent(in) :: ntrees
integer, intent(inout) :: cmap(0:)
logical, intent(out) :: ok
type(huff_t) :: t
integer :: rlemax, i, s, reps, mtf(0:255), idx, v, k
cmap = 0
if (ntrees < 2) then
   ok = .true.
   return
end if
rlemax = 0
if (getbits(inp, br, 1) == 1) rlemax = getbits(inp, br, 4) + 1
call read_prefix_code(inp, br, ntrees + rlemax, t, ok)
if (.not. ok) return
i = 0
do while (i < size(cmap))
   s = read_sym(inp, br, t)
   if (s < 0 .or. br%over > 8) then
      ok = .false.
      return
   end if
   if (s == 0) then
      cmap(i) = 0
      i = i + 1
   else if (s <= rlemax) then
      reps = shiftl(1, s) + getbits(inp, br, s)
      if (i + reps > size(cmap)) then
         ok = .false.
         return
      end if
      cmap(i:i + reps - 1) = 0
      i = i + reps
   else
      cmap(i) = s - rlemax
      i = i + 1
   end if
end do
if (getbits(inp, br, 1) == 1) then
   mtf = [(k, k = 0, 255)]
   do i = 0, size(cmap) - 1
      idx = cmap(i)
      v = mtf(idx)
      cmap(i) = v
      if (idx > 0) mtf(1:idx) = mtf(0:idx - 1)
      mtf(0) = v
   end do
end if
if (any(cmap >= ntrees)) ok = .false.
end subroutine read_context_map

! ================================================================ decoder

subroutine brotli_decompress(inp, out, ok, msg)
! decompress the brotli stream inp, appending the output to out; ok = .false. for an invalid
! or truncated stream, or when the static dictionary is needed but cannot be read (msg says why)
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
character(len=:), allocatable, intent(out), optional :: msg
type(bitreader) :: br
character(len=:), allocatable :: m
integer :: wbits, wsize, fstart, last4(4), p1, p2, islast, mn, skb, skl, mlen, i, n
! state of the current compressed meta-block shared by its internal procedures
integer :: nbl(3), btype(3), bprev(3), blen(3), produced
type(huff_t) :: btree(3), bctree(3)
ok = .true.
m = ''
br%n = size(inp)
fstart = out%n
if (.not. allocated(out%b)) call bb_reserve(out, 1024)
last4 = [4, 11, 15, 16]
p1 = 0; p2 = 0
! window size (section 9.1)
if (getbits(inp, br, 1) == 0) then
   wbits = 16
else
   n = getbits(inp, br, 3)
   if (n /= 0) then
      wbits = 17 + n
   else
      n = getbits(inp, br, 3)
      if (n == 1) then
         ok = .false.
         m = 'brotli: large-window streams are not RFC 7932'
      else if (n /= 0) then
         wbits = 8 + n
      else
         wbits = 17
      end if
   end if
end if
if (ok) wsize = shiftl(1, wbits) - 16
do while (ok)
   islast = getbits(inp, br, 1)
   if (islast == 1) then
      if (getbits(inp, br, 1) == 1) exit
   end if
   mn = getbits(inp, br, 2)
   if (mn == 3) then
      ! metadata meta-block: skipped
      if (getbits(inp, br, 1) /= 0) then
         ok = .false.
         exit
      end if
      skb = getbits(inp, br, 2)
      skl = 0
      if (skb > 0) skl = getbits(inp, br, 8*skb) + 1
      call align_byte(inp, br, ok)
      do i = 1, skl
         n = getbits(inp, br, 8)
      end do
   else
      mlen = getbits(inp, br, 4*(mn + 4)) + 1
      ! the ISUNCOMPRESSED bit is present only when islast == 0 (nested so that getbits is
      ! never evaluated otherwise: Fortran does not guarantee short-circuit evaluation)
      n = 0
      if (islast == 0) n = getbits(inp, br, 1)
      if (n == 1) then
         ! uncompressed meta-block
         call align_byte(inp, br, ok)
         call bb_reserve(out, mlen)
         do i = 1, mlen
            out%n = out%n + 1
            out%b(out%n) = to_byte(getbits(inp, br, 8))
         end do
         if (mlen >= 2) p2 = iand(int(out%b(out%n - 1)), 255)
         if (mlen == 1) p2 = p1
         p1 = iand(int(out%b(out%n)), 255)
      else
         call compressed_block()
      end if
   end if
   if (br%over*8 > br%cnt) ok = .false.
   if (islast == 1) exit
end do
if (ok .and. br%over*8 > br%cnt) ok = .false.
if (.not. ok .and. len(m) == 0) m = 'brotli: invalid or truncated stream'
if (present(msg)) msg = m

contains

subroutine compressed_block()
! one compressed meta-block of mlen bytes (section 9.2, 9.3)
integer :: npostfix, ndirect, ntl, ntd, dalph, k, cmd, cell, ic, cc, ilen, clen, j, cid, lit, dcode, &
   dist, maxd, cidd, mode, hcode, lcode, nb, offset
integer, allocatable :: cmode(:), cmapl(:), cmapd(:)
type(huff_t), allocatable :: hl(:), hi(:), hd(:)
logical :: implicit0
do k = 1, 3
   nbl(k) = read_varnum(inp, br)
   btype(k) = 0
   bprev(k) = 1
   if (nbl(k) >= 2) then
      call read_prefix_code(inp, br, nbl(k) + 2, btree(k), ok)
      if (ok) call read_prefix_code(inp, br, 26, bctree(k), ok)
      if (.not. ok) return
      blen(k) = read_block_count(inp, br, bctree(k))
      if (blen(k) < 0) then
         ok = .false.
         return
      end if
   else
      blen(k) = 16777216
   end if
end do
npostfix = getbits(inp, br, 2)
ndirect = shiftl(getbits(inp, br, 4), npostfix)
allocate (cmode(0:nbl(1) - 1))
do k = 0, nbl(1) - 1
   cmode(k) = getbits(inp, br, 2)
end do
ntl = read_varnum(inp, br)
allocate (cmapl(0:64*nbl(1) - 1))
call read_context_map(inp, br, ntl, cmapl, ok)
if (.not. ok) return
ntd = read_varnum(inp, br)
allocate (cmapd(0:4*nbl(3) - 1))
call read_context_map(inp, br, ntd, cmapd, ok)
if (.not. ok) return
allocate (hl(0:ntl - 1), hi(0:nbl(2) - 1), hd(0:ntd - 1))
do k = 0, ntl - 1
   call read_prefix_code(inp, br, 256, hl(k), ok)
   if (.not. ok) return
end do
do k = 0, nbl(2) - 1
   call read_prefix_code(inp, br, 704, hi(k), ok)
   if (.not. ok) return
end do
dalph = 16 + ndirect + shiftl(48, npostfix)
do k = 0, ntd - 1
   call read_prefix_code(inp, br, dalph, hd(k), ok)
   if (.not. ok) return
end do
if (br%over*8 > br%cnt) then
   ok = .false.
   return
end if
call bb_reserve(out, mlen)
produced = 0
do while (produced < mlen)
   if (br%over > 8) then
      ok = .false.
      return
   end if
   if (blen(2) == 0) call switch_block(2)
   if (.not. ok) return
   blen(2) = blen(2) - 1
   cmd = read_sym(inp, br, hi(btype(2)))
   if (cmd < 0) then
      ok = .false.
      return
   end if
   cell = shiftr(cmd, 6)
   ic = CELL_INS(cell) + iand(shiftr(cmd, 3), 7)
   cc = CELL_CPY(cell) + iand(cmd, 7)
   ilen = INS_BASE(ic) + getbits(inp, br, INS_EXTRA(ic))
   clen = CPY_BASE(cc) + getbits(inp, br, CPY_EXTRA(cc))
   implicit0 = cmd < 128
   if (produced + ilen > mlen) then
      ok = .false.
      return
   end if
   do j = 1, ilen
      if (blen(1) == 0) call switch_block(1)
      if (.not. ok) return
      blen(1) = blen(1) - 1
      mode = cmode(btype(1))
      cid = ior(CONTEXT_LUT(512*mode + p1), CONTEXT_LUT(512*mode + 256 + p2))
      lit = read_sym(inp, br, hl(cmapl(64*btype(1) + cid)))
      if (lit < 0) then
         ok = .false.
         return
      end if
      out%n = out%n + 1
      out%b(out%n) = to_byte(lit)
      p2 = p1
      p1 = lit
   end do
   produced = produced + ilen
   if (produced >= mlen) exit
   if (implicit0) then
      dcode = 0
      dist = last4(1)
   else
      if (blen(3) == 0) call switch_block(3)
      if (.not. ok) return
      blen(3) = blen(3) - 1
      cidd = min(clen, 5) - 2
      dcode = read_sym(inp, br, hd(cmapd(4*btype(3) + cidd)))
      if (dcode < 0) then
         ok = .false.
         return
      end if
      if (dcode < 16) then
         dist = last4(DSHORT_IDX(dcode)) + DSHORT_DELTA(dcode)
         if (dist <= 0) then
            ok = .false.
            return
         end if
      else if (dcode < 16 + ndirect) then
         dist = dcode - 15
      else
         nb = 1 + shiftr(dcode - ndirect - 16, npostfix + 1)
         hcode = shiftr(dcode - ndirect - 16, npostfix)
         lcode = iand(dcode - ndirect - 16, shiftl(1, npostfix) - 1)
         offset = shiftl(2 + iand(hcode, 1), nb) - 4
         dist = shiftl(offset + getbits(inp, br, nb), npostfix) + lcode + ndirect + 1
      end if
   end if
   maxd = min(wsize, out%n - fstart)
   if (dist > maxd) then
      ! static dictionary reference (section 8)
      call dictionary_word(dist - maxd - 1, clen, k)
      if (.not. ok) return
      produced = produced + k
   else
      if (dcode /= 0) then
         last4(2:4) = last4(1:3)
         last4(1) = dist
      end if
      if (produced + clen > mlen) then
         ok = .false.
         return
      end if
      do j = 1, clen
         out%b(out%n + j) = out%b(out%n + j - dist)
      end do
      out%n = out%n + clen
      produced = produced + clen
   end if
   p1 = iand(int(out%b(out%n)), 255)
   if (out%n - fstart >= 2) then
      p2 = iand(int(out%b(out%n - 1)), 255)
   else
      p2 = 0
   end if
end do
if (produced /= mlen) ok = .false.
end subroutine compressed_block

subroutine switch_block(k)
! block switch command for category k (1 literals, 2 insert-and-copy, 3 distances)
integer, intent(in) :: k
integer :: s, nt
s = read_sym(inp, br, btree(k))
if (s < 0) then
   ok = .false.
   return
end if
if (s == 0) then
   nt = bprev(k)
else if (s == 1) then
   nt = btype(k) + 1
else
   nt = s - 2
end if
if (nt >= nbl(k)) nt = nt - nbl(k)
bprev(k) = btype(k)
btype(k) = nt
blen(k) = read_block_count(inp, br, bctree(k))
if (blen(k) < 0) ok = .false.
end subroutine switch_block

subroutine dictionary_word(wid, wlen, written)
! word wid of length wlen of the static dictionary with its transform, appended to out
integer, intent(in) :: wid, wlen
integer, intent(out) :: written
integer :: idx, tid, off, ty, skip, cut, l, i, pfx, sfx, w(24), step
written = 0
if (wlen < 4 .or. wlen > 24) then
   ok = .false.
   return
end if
call ensure_dictionary(ok, m)
if (.not. ok) return
idx = iand(wid, shiftl(1, NDBITS(wlen)) - 1)
tid = shiftr(wid, NDBITS(wlen))
if (tid >= 121) then
   ok = .false.
   return
end if
off = doffset(wlen) + idx*wlen
ty = TRANSFORM_TYPE(tid)
pfx = TRANSFORM_PREFIX(tid)
sfx = TRANSFORM_SUFFIX(tid)
skip = 0; cut = 0
if (ty <= 9) cut = ty
if (ty >= 12 .and. ty <= 20) skip = ty - 11
l = max(0, wlen - skip - cut)
do i = 1, l
   w(i) = iand(int(dict(off + skip + i)), 255)
end do
if (ty == 10 .and. l > 0) then
   step = to_upper(w, 1, l)
else if (ty == 11) then
   i = 1
   do while (i <= l)
      i = i + to_upper(w, i, l)
   end do
end if
written = (AFFIX_OFFSET(pfx + 1) - AFFIX_OFFSET(pfx)) + l + (AFFIX_OFFSET(sfx + 1) - AFFIX_OFFSET(sfx))
if (produced + written > mlen) then
   ok = .false.
   return
end if
call bb_reserve(out, written)
dict_refs = dict_refs + 1
transform_used(tid) = .true.
do i = AFFIX_OFFSET(pfx), AFFIX_OFFSET(pfx + 1) - 1
   out%n = out%n + 1
   out%b(out%n) = to_byte(AFFIX_BYTES(i))
end do
do i = 1, l
   out%n = out%n + 1
   out%b(out%n) = to_byte(w(i))
end do
do i = AFFIX_OFFSET(sfx), AFFIX_OFFSET(sfx + 1) - 1
   out%n = out%n + 1
   out%b(out%n) = to_byte(AFFIX_BYTES(i))
end do
end subroutine dictionary_word

end subroutine brotli_decompress

integer function to_upper(w, i, l) result(step)
! the uppercase transform of the UTF-8 sequence at w(i) (bytes past l are not changed)
integer, intent(inout) :: w(:)
integer, intent(in) :: i, l
if (w(i) < 192) then
   if (w(i) >= 97 .and. w(i) <= 122) w(i) = ieor(w(i), 32)
   step = 1
else if (w(i) < 224) then
   if (i + 1 <= l) w(i + 1) = ieor(w(i + 1), 32)
   step = 2
else
   if (i + 2 <= l) w(i + 2) = ieor(w(i + 2), 5)
   step = 3
end if
end function to_upper

end module qis_brotli
